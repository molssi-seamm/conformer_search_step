# -*- coding: utf-8 -*-

"""Non-graphical part of the Conformer Search step in a SEAMM flowchart"""

import ctypes
import logging
import os
from pathlib import Path
import pprint  # noqa: F401
import shutil
import string
import subprocess
import sys
import threading
import time
import traceback

import openbabel
import openbabel.openbabel as ob
from packaging.version import parse as parse_version
import rdkit

# import openbabel.pybel as pybel

import conformer_search_step
import molsystem
import seamm
import seamm_util
from seamm_util import ureg, Q_  # noqa: F401
import seamm_util.printing as printing
from seamm_util.printing import FormattedText as __

# In addition to the normal logger, two logger-like printing facilities are
# defined: "job" and "printer". "job" send output to the main job.out file for
# the job, and should be used very sparingly, typically to echo what this step
# will do in the initial summary of the job.
#
# "printer" sends output to the file "step.out" in this steps working
# directory, and is used for all normal output from this step.

logger = logging.getLogger(__name__)
job = printing.getPrinter()
printer = printing.getPrinter("Conformer Search")

if "OpenBabel_version" not in globals():
    OpenBabel_version = None

# Add this module's properties to the standard properties
path = Path(__file__).parent / "data"
csv_file = path / "properties.csv"
if path.exists():
    molsystem.add_properties_from_file(csv_file)


class OutputGrabber(object):
    """Class used to grab standard output or another stream.

    see https://stackoverflow.com/questions/24277488/in-python-how-to-capture-the-stdout-from-a-c-shared-library-to-a-variable/29834357#29834357  # noqa: E501
    """

    escape_char = "\b"

    def __init__(self, stream=None, threaded=False):
        self.origstream = stream
        self.threaded = threaded
        if self.origstream is None:
            self.origstream = sys.stdout
        self.origstreamfd = self.origstream.fileno()
        self.capturedtext = ""
        # Create a pipe so the stream can be captured:
        self.pipe_out, self.pipe_in = os.pipe()

    def __enter__(self):
        self.start()
        return self

    def __exit__(self, type, value, traceback):
        self.stop()

    def start(self):
        """
        Start capturing the stream data.
        """
        self.capturedtext = ""
        # Save a copy of the stream:
        self.streamfd = os.dup(self.origstreamfd)
        # Replace the original stream with our write pipe:
        os.dup2(self.pipe_in, self.origstreamfd)
        if self.threaded:
            # Start thread that will read the stream:
            self.workerThread = threading.Thread(target=self.readOutput)
            self.workerThread.start()
            # Make sure that the thread is running and os.read() has executed:
            time.sleep(0.01)

    def stop(self):
        """
        Stop capturing the stream data and save the text in `capturedtext`.
        """
        # Print the escape character to make the readOutput method stop:
        self.origstream.write(self.escape_char)
        # Flush the stream to make sure all our data goes in before
        # the escape character:
        self.origstream.flush()
        if self.threaded:
            # wait until the thread finishes so we are sure that
            # we have until the last character:
            self.workerThread.join()
        else:
            self.readOutput()
        # Close the pipe:
        os.close(self.pipe_in)
        os.close(self.pipe_out)
        # Restore the original stream:
        os.dup2(self.streamfd, self.origstreamfd)
        # Close the duplicate stream:
        os.close(self.streamfd)

    def readOutput(self):
        """
        Read the stream data (one byte at a time)
        and save the text in `capturedtext`.
        """
        while True:
            char = os.read(self.pipe_out, 1).decode(self.origstream.encoding)
            if not char or self.escape_char in char:
                break
            self.capturedtext += char


class ConformerSearch(seamm.Node):
    """
    The non-graphical part of a Conformer Search step in a flowchart.

    Attributes
    ----------
    parser : configargparse.ArgParser
        The parser object.

    options : tuple
        It contains a two item tuple containing the populated namespace and the
        list of remaining argument strings.

    subflowchart : seamm.Flowchart
        A SEAMM Flowchart object that represents a subflowchart, if needed.

    parameters : ConformerSearchParameters
        The control parameters for Conformer Search.

    See Also
    --------
    TkConformerSearch,
    ConformerSearch, ConformerSearchParameters
    """

    def __init__(
        self,
        flowchart=None,
        title="Conformer Search",
        namespace="org.molssi.seamm",
        extension=None,
        logger=logger,
    ):
        """A step for Conformer Search in a SEAMM flowchart.

        You may wish to change the title above, which is the string displayed
        in the box representing the step in the flowchart.

        Parameters
        ----------
        flowchart: seamm.Flowchart
            The non-graphical flowchart that contains this step.

        title: str
            The name displayed in the flowchart.
        extension: None
            Not yet implemented
        logger : Logger = logger
            The logger to use and pass to parent classes

        Returns
        -------
        None
        """
        logger.debug(f"Creating Conformer Search {self}")

        self.subflowchart = seamm.Flowchart(
            parent=self, name="Conformer Search", namespace=namespace
        )

        super().__init__(
            flowchart=flowchart,
            title="Conformer Search",
            extension=extension,
            module=__name__,
            logger=logger,
        )

        self._metadata = conformer_search_step.metadata
        self.parameters = conformer_search_step.ConformerSearchParameters()
        self._file_handler = None

    @property
    def version(self):
        """The semantic version of this module."""
        return conformer_search_step.__version__

    @property
    def git_revision(self):
        """The git version of this module."""
        return conformer_search_step.__git_revision__

    def description_text(self, P=None, short=False):
        """Create the text description of what this step will do.
        The dictionary of control values is passed in as P so that
        the code can test values, etc.

        Parameters
        ----------
        P: dict
            An optional dictionary of the current values of the control
            parameters.
        Returns
        -------
        str
            A description of the current step.
        """
        if P is None:
            P = self.parameters.values_to_dict()

        n_steps = P["n_steps"]
        forcefield = P["forcefield"]
        ff_name = forcefield.split()[0]

        text = f"The initial structure will be optimized using the {ff_name} "
        text += f"forcefield for up to {n_steps} of minimization. "
        method = P["method"]
        if method == "default":
            text = (
                "The conformer search will use the systematic algorithm "
                "for smaller systems or the energy weighted algorithm, "
                f"with up to {P['n_conformer_steps']} steps of minimization for "
                "each conformer."
            )
        elif method in ("systematic", "energy weighted"):
            text = (
                f"The conformer search will use the {method} algorithm "
                f"with up to {P['n_conformer_steps']} steps of minimization for "
                "each conformer."
            )
        elif method == "genetic":
            text = "The conformer search will use the genetic algorithm."
        elif method == "distance geometry":
            text = (
                f"{P['n_conformers']} conformers will be created using the "
                "distance-geometry algorithm, "
                f"with up to {P['n_conformer_steps']} steps of minimization for "
                "each conformer."
            )
        else:
            text += (
                "The type of conformer search will be decided at run-time "
                f"by {method}."
            )

        # Make sure the subflowchart has the data from the parent flowchart
        self.subflowchart.root_directory = self.flowchart.root_directory
        self.subflowchart.executor = self.flowchart.executor
        self.subflowchart.in_jobserver = self.subflowchart.in_jobserver

        if not short:
            # The subflowchart
            self.subflowchart.root_directory = self.flowchart.root_directory

            # Get the first real node
            node = self.subflowchart.get_node("1").next()

            if node is not None:
                text += "\n\nEach conformer will then be optimized as follows:\n"

            while node is not None:
                try:
                    text += __(node.description_text()).__str__()
                except Exception as e:
                    print(f"Error describing conformer search flowchart: {e} in {node}")
                    logger.critical(
                        f"Error describing conformer search flowchart: {e} in {node}"
                    )
                    raise
                except:  # noqa: E722
                    print(
                        "Unexpected error describing conformer search flowchart: "
                        f"{sys.exc_info()[0]} in {str(node)}"
                    )
                    logger.critical(
                        "Unexpected error describing conformer search flowchart: "
                        f"{sys.exc_info()[0]} in {str(node)}"
                    )
                    raise
                text += "\n"
                node = node.next()

        text += (
            f"All conformers {P['energy cutoff']} above the lowest energy will be "
            "discarded."
        )

        text += (
            f" The first conformer will {P['structure handling'].lower()}. "
            " Subsequent conformers will "
            f"{P['subsequent structure handling'].lower()}. "
        )
        sysname = P["system name"]
        if sysname == "use SMILES string":
            text += "The system name(s) will be the SMILES of the structure,"
        elif sysname == "use Canonical SMILES string":
            text += "The system name(s) will be the canonical SMILES of the structure,"
        elif sysname == "keep current name":
            text += "The system will keep its current name,"
        elif sysname == "conformer {number}":
            text += "The system name will be 'conformer <number>',"

        confname = P["configuration name"]
        if confname == "use SMILES string":
            text += "the configuration name(s) will be the SMILES of the structure."
        elif confname == "use Canonical SMILES string":
            text += (
                "the configuration name(s) will be the canonical SMILES of the "
                "structure."
            )
        elif confname == "keep current name":
            text += "The configuration will keep its current name."
        elif confname == "conformer {number}":
            text += "The configuration name will be 'conformer <number>'."

        return self.header + "\n" + __(text, **P, indent=4 * " ").__str__()

    def create_parser(self):
        """Setup the command-line / config file parser"""
        parser_name = "conformer-search-step"
        parser = seamm_util.getParser()

        # Remember if the parser exists ... this type of step may have been
        # found before
        parser_exists = parser.exists(parser_name)

        # Create the standard options, e.g. log-level
        super().create_parser(name=parser_name)

        if not parser_exists:
            # Any options for diffusivity itself
            parser.add_argument(
                parser_name,
                "--html",
                action="store_true",
                help="whether to write out html files for graphs, etc.",
            )

        # Now need to walk through the steps in the subflowchart...
        node = self.subflowchart.get_node("1").next()
        self.subflowchart.reset_visited()
        while node is not None:
            node = node.create_parser()

        return self.next()

    def run(self):
        """Run a Conformer Search step.

        Parameters
        ----------
        None

        Returns
        -------
        seamm.Node
            The next node object in the flowchart.
        """
        global OpenBabel_version

        next_node = super().run(printer)
        # Get the values of the parameters, dereferencing any variables
        P = self.parameters.current_values_to_dict(
            context=seamm.flowchart_variables._data
        )

        # Print what we are doing
        printer.important(__(self.description_text(P), indent=self.indent))

        method = P["method"]

        # Add the citations for Open Babel
        self.references.cite(
            raw=self._bibliography["openbabel"],
            alias="openbabel_jcinf",
            module="quickmin_step",
            level=1,
            note="The principle Open Babel citation.",
        )

        # See if we can get the version of obabel
        if OpenBabel_version is None:
            path = shutil.which("obabel")
            if path is not None:
                path = Path(path).expanduser().resolve()
                try:
                    result = subprocess.run(
                        [str(path), "--version"],
                        stdin=subprocess.DEVNULL,
                        capture_output=True,
                        text=True,
                    )
                except Exception:
                    OpenBabel_version = "unknown"
                else:
                    OpenBabel_version = "unknown"
                    lines = result.stdout.splitlines()
                    for line in lines:
                        line = line.strip()
                        tmp = line.split()
                        if len(tmp) == 9 and tmp[0] == "Open":
                            OpenBabel_version = {
                                "version": tmp[2],
                                "month": tmp[4],
                                "year": tmp[6],
                            }
                        break

        if isinstance(OpenBabel_version, dict):
            try:
                template = string.Template(self._bibliography["obabel"])

                citation = template.substitute(
                    month=OpenBabel_version["month"],
                    version=OpenBabel_version["version"],
                    year=OpenBabel_version["year"],
                )

                self.references.cite(
                    raw=citation,
                    alias="obabel-exe",
                    module="quickmin_step",
                    level=1,
                    note="The principle citation for the Open Babel executables.",
                )
            except Exception:
                pass
        # Add the citations for Open Babel
        self.references.cite(
            raw=self._bibliography["bs93"],
            alias="PATTY",
            module="quickmin_step",
            level=1,
            note="The atom typer in OpenBabel.",
        )

        directory = Path(self.directory)
        directory.mkdir(parents=True, exist_ok=True)

        # Get the current system and configuration (ignoring the system...)
        system, configuration = self.get_system_configuration(None)

        obmol = configuration.to_OBMol()
        # The conformers move the atoms, so drop the coordinates that to_OBMol
        # stores as a data item: from_OBMol would otherwise use them (molsystem
        # < 2026.12.4, every conformer had the input geometry) or refuse the
        # molecule as inconsistent (molsystem >= 2026.12.4).
        xyz_item = obmol.GetData("SEAMM|XYZ|json|")
        if xyz_item is not None:
            obmol.DeleteData(xyz_item)
        obmol2 = ob.OBMol(obmol)

        # see
        # https://stackoverflow.com/questions/50978464/redirect-logs-to-file-in-pybel
        out = OutputGrabber(sys.stderr)

        if P["try next forcefield"]:
            available = ("GAFF", "MMFF94s", "UFF")
            i = available.index(P["forcefield"].split()[0])
            for ff_name in available[i:]:
                obFF = ob.OBForceField.FindForceField(ff_name)

                if obFF is None:
                    self.logger.warning(f"Couldn't find forcefield '{ff_name}'")
                    continue

                obFF.SetLogToStdErr()
                obFF.SetLogLevel(1)
                with out:
                    if not obFF.Setup(obmol):
                        if ff_name == available[-1]:
                            raise RuntimeError(
                                "Could not find a forcefield for the molecule"
                            )
                        continue
                    obFF.ConjugateGradients(P["n_steps"])
                    obFF.GetCoordinates(obmol)

                    energy = obFF.Energy(False)
                    units = obFF.GetUnit()
                break
        else:
            ff_name = P["forcefield"].split()[0]
            obFF = ob.OBForceField.FindForceField(ff_name)

            if obFF is None:
                raise RuntimeError(f"Couldn't find forcefield '{ff_name}'")

            obFF.SetLogToStdErr()
            obFF.SetLogLevel(1)
            with out:
                if not obFF.Setup(obmol):
                    raise RuntimeError(
                        f"Could not assign forcefield {ff_name} to the molecule"
                    )

                obFF.ConjugateGradients(P["n_steps"])
                obFF.GetCoordinates(obmol)

                energy = obFF.Energy(False)
                units = obFF.GetUnit()
        path = Path(self.directory) / "min.out"
        path.write_text(out.capturedtext)
        # Check for convergence

        lines = out.capturedtext.splitlines()
        tmp = lines[-2].split()
        if len(tmp) == 3:
            n_iterations = tmp[0]
        else:
            n_iterations = "unknown"
        converged = "HAS CONVERGED" in lines[-1]

        # Set up the results data
        data = {}
        if units == "kJ/mol":
            data["initial total energy"] = energy
        else:
            data["initial total energy"] = Q_(energy, units).m_as("kJ/mol")
        energy = data["initial total energy"]

        if converged:
            text = (
                f"The initial minimization converged in {n_iterations} steps to "
                f"{energy:.3f} kJ/mol."
            )
        else:
            text = (
                f"The initial minimization did not converge in {n_iterations} steps! "
                f"The final energy was {energy:.3f} kJ/mol."
            )
            text += " Details are in 'min.out'."

        # Now for the conformer search
        e_cutoff = P["energy cutoff"].m_as("kJ/mol")
        n_rotors = obmol.NumRotors()

        if n_rotors == 0:
            text += "The molecule has no rotatable bonds."
            n_rotamers = 0
        else:
            # How many rotamers?
            rl = ob.OBRotorList()
            rl.Setup(obmol)
            it = rl.BeginRotors()
            rotor = rl.BeginRotor(it)

            if rotor is None:
                n_rotamers = 0
            else:
                n_rotamers = rotor.Size()
                while True:
                    rotor = rl.NextRotor(it)
                    if rotor is None:
                        break
                    n_rotamers *= rotor.Size()

            if method == "default" and P["n_conformers"] >= n_rotamers:
                method = "systematic"
            else:
                method = "energy weighted"

            text += (
                f" The molecule has {n_rotors} rotatable bonds, and {n_rotamers} "
                f"rotamers, which will be searched using the {method} algorithm."
            )
        printer.normal(__(text, indent=self.indent + 4 * " "))
        text = ""
        skip_first = False

        out = OutputGrabber(sys.stderr)
        with out:
            if method == "genetic":
                cs = ob.OBConformerSearch()
                cs.Setup(obmol)
                if not (parse_version(openbabel.__version__) > parse_version("3.1.0")):
                    self.logger.warn(
                        "Scorer and filter only work with openbabel version > 3.1.0. "
                        "Proceeding without scorer or filter.",
                    )
                else:
                    cutoff = 0.5
                    vdw_factor = 0.5
                    check_hydrogens = True
                    cs.SetFilter(
                        ob.OBStericConformerFilter(cutoff, vdw_factor, check_hydrogens)
                    )
                    cs.SetScore(ob.OBEnergyConformerScore())

                cs.Search()
                cs.GetConformers(obmol)
            elif method == "energy weighted":
                obFF.WeightedRotorSearch(P["n_conformers"], P["n_conformer_steps"])
                obFF.GetConformers(obmol)
                skip_first = True
            elif method == "systematic":
                obFF.SystematicRotorSearch(P["n_conformer_steps"])
                obFF.GetConformers(obmol)
            elif method == "distance geometry":
                tmpmol = ob.OBMol(obmol)
                for c in range(P["n_conformers"]):
                    print(f"conformer {c + 1}")
                    # tmpmol.DistanceGeometry()
                    # obFF.Setup(tmpmol)
                    obFF.Setup(tmpmol)
                    obFF.DistanceGeometry()
                    obFF.ConjugateGradients(P["n_conformer_steps"])
                    # obFF.GetCoordinates(obmol)
                    obmol.AddConformation(tmpmol.GetCoordinates())

        path = Path(self.directory) / "conformers.out"
        path.write_text(out.capturedtext)

        # Create a temporary system database
        system_db = self.get_variable("_system_db")
        tmp_db = molsystem.SystemDB(filename="file:tmp_db?mode=memory&cache=shared")
        self.set_variable("_system_db", tmp_db)
        try:
            Es = obmol.GetEnergies()
            if units != "kJ/mol":
                factor = Q_(1.0, units).m_as("kJ/mol")
                Es = [E * factor for E in Es]
            if skip_first:
                Es = Es[1:]
            text += f"\nGenerated {len(Es)} conformers."
            n_atoms = obmol.NumAtoms()
            configs = {}
            mols = {
                c: {
                    "E": E,
                    "mol": ob.OBMol(obmol2),
                }
                for c, E in enumerate(Es)
            }
            for c, E in enumerate(Es):
                tmp2 = (ctypes.c_double * 3 * n_atoms).from_address(
                    int(obmol.GetConformer(c))
                )
                XYZ = [list(v) for v in list(tmp2)]

                for xyz, ob_atom in zip(XYZ, ob.OBMolAtomIter(mols[c]["mol"])):
                    x, y, z = xyz
                    ob_atom.SetVector(x, y, z)

                for xyz, ob_atom in zip(XYZ, ob.OBMolAtomIter(obmol)):
                    x, y, z = xyz
                    ob_atom.SetVector(x, y, z)
                obmol.ToInertialFrame()

                tmp_system = tmp_db.create_system(name=f"initial {c}")
                conf1 = tmp_system.create_configuration(name="conformer")
                conf1.from_OBMol(obmol)

                configs[c] = {
                    "Eff": E,
                    "system": tmp_system,
                    "ff": conf1,
                    "duplicate": False,
                }

                self.logger.debug(f"{c:3d}: {E:9.3f}")

            # Sort resulting conformers by energy, get the RMSDs
            # and filter out duplicates
            cs = sorted(
                [(c, d["Eff"]) for c, d in configs.items()],
                key=lambda E: E[1],
            )
            E0 = cs[0][1]

            # Cut the list at the cutoff energy
            cs = [(c, E) for c, E in cs if E - E0 <= e_cutoff]
            text += (
                f" After optimizing with the forcefield there were {len(cs)} "
                "conformers within the energy cutoff."
            )

            n_conformers = 0
            n_duplicates = 0
            rmsd_cut = P["rmsd cutoff"]
            ptr = 0
            for c, E in cs:
                ptr += 1
                if configs[c]["duplicate"]:
                    continue
                n_conformers += 1
                line = f"{c:2d} {E:9.3f}"
                js = [c2 for c2, E2 in cs[ptr:] if not configs[c2]["duplicate"]]
                rmsds = [
                    configs[c]["ff"].RMSD(configs[j]["ff"], symmetry=True) for j in js
                ]
                for j, data in zip(js, rmsds):
                    rmsd = data["RMSD"]
                    line += f" {rmsd:5.2f}"
                    if rmsd < rmsd_cut:
                        n_duplicates += 1
                        configs[j]["duplicate"] = True
                        configs[j]["duplicate of"] = c
                self.logger.debug(line)

            if n_duplicates > 0:
                text += (
                    f" There were {n_duplicates} duplicates, leaving {n_conformers} "
                    "conformers."
                )
            printer.normal(__(text, indent=self.indent + 4 * " "))
            text = ""

            # Make a dictionary with just the final conformers
            c = 0
            conformer = {}
            for cid, E in cs:
                if not configs[cid]["duplicate"]:
                    c += 1
                    data = configs[cid]
                    conformer[c] = {
                        "Eff": data["Eff"],
                        "ff": data["ff"],
                        "duplicate": False,
                    }

            # Run the subflowchart on each conformer

            # Get the first real node
            first_node = self.subflowchart.get_node("1").next()
            if first_node is not None:
                # Find the handler for job.out and set the level up
                job_handler = None
                out_handler = None
                for handler in job.handlers:
                    if (
                        isinstance(handler, logging.FileHandler)
                        and "job.out" in handler.baseFilename
                    ):
                        job_handler = handler
                        job_level = job_handler.level
                        job_handler.setLevel(printing.JOB)
                    elif isinstance(handler, logging.StreamHandler):
                        out_handler = handler
                        out_level = out_handler.level
                        out_handler.setLevel(printing.JOB)

                # Ensure the nodes have their options
                node = first_node
                while node is not None:
                    node.all_options = self.all_options
                    node = node.next()

                # Loop over conformers
                fmt = f"0{len(str(n_conformers + 1))}"
                for c, data in conformer.items():
                    tmp_configuration = data["ff"]
                    tmp_system = tmp_configuration.system
                    tmp_db.system = tmp_system
                    tmp_system.configuration = tmp_configuration

                    # Direct most output to iteration.out
                    run_dir = Path(self.directory) / f"conformer_{c:{fmt}}"
                    run_dir.mkdir(parents=True, exist_ok=True)

                    # Write the initial structure for viewing
                    tmp_configuration.to_sdf(run_dir / "initial.sdf")

                    # Capture an RDKMol object for RMSD later
                    rdkmol = tmp_configuration.to_RDKMol()

                    # A handler for the file
                    if self._file_handler is not None:
                        self._file_handler.close()
                        job.removeHandler(self._file_handler)
                    path = run_dir / "Conformer.out"
                    path.unlink(missing_ok=True)
                    self._file_handler = logging.FileHandler(path)
                    self._file_handler.setLevel(printing.NORMAL)
                    formatter = logging.Formatter(fmt="{message:s}", style="{")
                    self._file_handler.setFormatter(formatter)
                    job.addHandler(self._file_handler)

                    # Add the run to the ids so the directory structure is reasonable
                    self.flowchart.reset_visited()
                    self.set_subids((*self._id, f"conformer_{c:{fmt}}"))

                    # Run through the steps in the loop body
                    node = first_node
                    try:
                        while node is not None:
                            node = node.run()
                    except DeprecationWarning as e:
                        printer.normal("\nDeprecation warning: " + str(e))
                        traceback.print_exc(file=sys.stderr)
                        traceback.print_exc(file=sys.stdout)
                    except Exception as e:
                        printer.job(f"Caught exception in conformer {c}: {str(e)}")
                        with open(run_dir / "stderr.out", "a") as fd:
                            traceback.print_exc(file=fd)
                        if "continue" in P["errors"]:
                            continue
                        elif "exit" in P["errors"]:
                            break
                        else:
                            raise
                    else:
                        if job_handler is not None:
                            job_handler.setLevel(job_level)
                        if out_handler is not None:
                            out_handler.setLevel(out_level)

                        final_configuration = tmp_db.system.configuration
                        E = self.get_variable("E")
                        data["E"] = E
                        data["RMSD"] = final_configuration.RMSD(rdkmol)
                        data["final"] = final_configuration

                        # Write the final structure for viewing
                        final_configuration.to_sdf(run_dir / "conformer.sdf")

                        if job_handler is not None:
                            job_handler.setLevel(printing.JOB)
                        if out_handler is not None:
                            out_handler.setLevel(printing.JOB)

                    self.logger.debug(f"End of conformer {c}")

                # Remove any redirection of printing.
                if self._file_handler is not None:
                    self._file_handler.close()
                    job.removeHandler(self._file_handler)
                    self._file_handler = None
                if job_handler is not None:
                    job_handler.setLevel(job_level)
                if out_handler is not None:
                    out_handler.setLevel(out_level)
        except Exception as e:
            self.set_variable("_system_db", system_db)
            print(e)
            raise
        self.set_variable("_system_db", system_db)

        # Sort resulting conformers by energy, get the RMSDs
        # and filter out duplicates
        cs = sorted(
            [(c, d["E"]) for c, d in conformer.items()],
            key=lambda E: E[1],
        )
        E0 = cs[0][1]

        # Transform 1st conformer to inertial frame
        conf = conformer[cs[0][0]]["final"]
        tmp = conf.to_OBMol()
        tmp.ToInertialFrame()
        conf.coordinates_from_OBMol(tmp)

        # Cut the list at the cutoff energy
        cs = [(c, E) for c, E in cs if E - E0 <= e_cutoff]
        text += (
            "\nAfter running the subflowchart and applying the energy cutoff there "
            f"were {len(cs)} conformers."
        )

        n_conformers = 0
        n_duplicates = 0
        rmsd_cut = P["rmsd cutoff"]
        ptr = 0
        for c, E in cs:
            ptr += 1
            if conformer[c]["duplicate"]:
                continue
            n_conformers += 1
            line = f"{c:2d} {E:9.3f}"
            js = [c2 for c2, E2 in cs[ptr:] if not conformer[c2]["duplicate"]]
            if ptr == 1:
                # Align to first structure
                rmsds = [
                    conformer[c]["final"].RMSD(conformer[j]["final"], align=True)
                    for j in js
                ]
            else:
                # just get rmsd
                rmsds = [conformer[c]["final"].RMSD(conformer[j]["final"]) for j in js]
            for j, rmsd in zip(js, rmsds):
                rmsd = rmsd["RMSD"]
                line += f" {rmsd:5.2f}"
                if rmsd < rmsd_cut:
                    n_duplicates += 1
                    conformer[j]["duplicate"] = True
                    conformer[j]["duplicate of"] = c
            self.logger.debug(line)
            print(line)

        cs = sorted(
            [
                (c, d["E"])
                for c, d in conformer.items()
                if not d["duplicate"] and d["E"] - E < e_cutoff
            ],
            key=lambda E: E[1],
        )

        if n_duplicates > 0:
            text += (
                f" There were {n_duplicates} duplicates, leaving "
                f"{n_conformers} final conformers."
            )

        # Save the structures
        mols = []
        legends = []
        c = 0
        for cid, E in cs:
            c += 1
            sdf_text = conformer[cid]["final"].to_sdf_text()
            if c == 1:
                if P["structure handling"] == "Create a new configuration":
                    configuration = system.create_configuration(make_current=True)
                elif P["structure handling"] == "Create a new system and configuration":
                    system = system_db.create_system()
                    configuration = system.create_configuration(make_current=True)
            else:
                if P["subsequent structure handling"] == "Create a new configuration":
                    configuration = system.create_configuration(make_current=False)
                else:
                    system = system_db.create_system(make_current=False)
                    configuration = system.create_configuration(make_current=False)

            configuration.from_sdf_text(sdf_text)

            # And the name of the system and configuration.
            if P["system name"] == "keep current name":
                pass
            elif P["system name"] == "use SMILES string":
                system.name = system.smiles
            elif P["system name"] == "use Canonical SMILES string":
                system.name = system.canonical_smiles
            else:
                system.name = P["system name"].format(number=c)

            if P["configuration name"] == "keep current name":
                pass
            elif P["configuration name"] == "use SMILES string":
                configuration.name = configuration.smiles
            elif P["configuration name"] == "use Canonical SMILES string":
                configuration.name = configuration.canonical_smiles
            else:
                configuration.name = P["configuration name"].format(number=c)

            mol2 = configuration.to_RDKMol()
            mol = rdkit.Chem.rdmolops.RemoveHs(mol2)
            legends.append(f"Conformer {c}: {E:.2f} kJ/mol")
            mols.append(mol)

            if False:
                rdkit.Chem.Draw.MolToFile(
                    mol,
                    f"conformer {c} ({cid}).svg",
                    legend=legends[-1],
                    size=(200, 200),
                )

        img = rdkit.Chem.Draw.MolsToGridImage(
            mols, legends=legends, subImgSize=(300, 300)
        )
        path = Path(self.directory) / "Conformers.png"
        img.save(path)

        # Remove the temporary database
        tmp_db.close()

        printer.normal(__(text, indent=self.indent + 4 * " "))
        printer.normal("")

        # Add the citation(s) for the forcefield
        if "MMFF94" in ff_name:
            self.references.cite(
                raw=self._bibliography["MMFF94-1"],
                alias="MMFF94-1",
                module="conformer_search_step",
                level=1,
                note="The main MMFF94 citation.",
            )
            if ff_name == "MMFF94s":
                self.references.cite(
                    raw=self._bibliography["MMFF94s"],
                    alias="MMFF94s",
                    module="conformer_search_step",
                    level=1,
                    note="The main MMFF94, static version, citation.",
                )
            # The remaining MMF94 citations
            for i in range(2, 6):
                citation = f"MMFF94-{i}"
                self.references.cite(
                    raw=self._bibliography[citation],
                    alias=citation,
                    module="conformer_search_step",
                    level=2,
                    note=f"The MMFF94 citation #{i}.",
                )
        else:
            self.references.cite(
                raw=self._bibliography[ff_name],
                alias=ff_name,
                module="conformer_search_step",
                level=1,
                note=f"The main {ff_name} citation.",
            )

        # Put any requested results into variables or tables
        self.store_results(
            configuration=configuration,
            data=data,
        )

        return next_node

    def set_id(self, node_id=()):
        """Sequentially number the subnodes"""
        self.logger.debug("Setting ids for subflowchart {}".format(self))
        if self.visited:
            return None
        else:
            self._id = node_id
            # self.set_subids(self._id)

            # and set our subnodes
            self.subflowchart.set_ids(self._id)

            self.visited = True
            return self.next()

    def set_subids(self, node_id=()):
        """Set the ids of the nodes in the subflowchart"""
        self.subflowchart.reset_visited()
        node = self.subflowchart.get_node("1").next()
        n = 1
        while node is not None:
            node = node.set_id((*node_id, str(n)))
            n += 1
