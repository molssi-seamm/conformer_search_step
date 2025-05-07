# -*- coding: utf-8 -*-
"""
Control parameters for the Conformer Search step in a SEAMM flowchart
"""

import logging
import seamm

logger = logging.getLogger(__name__)


class ConformerSearchParameters(seamm.Parameters):
    """
    The control parameters for Conformer Search.

    You need to replace the "time" entry in dictionary below these comments with the
    definitions of parameters to control this step. The keys are parameters for the
    current plugin,the values are dictionaries as outlined below.

    Examples
    --------
    ::

        parameters = {
            "time": {
                "default": 100.0,
                "kind": "float",
                "default_units": "ps",
                "enumeration": tuple(),
                "format_string": ".1f",
                "description": "Simulation time:",
                "help_text": ("The time to simulate in the dynamics run.")
            },
        }

    parameters : {str: {str: str}}
        A dictionary containing the parameters for the current step.
        Each key of the dictionary is a dictionary that contains the
        the following keys:

    parameters["default"] :
        The default value of the parameter, used to reset it.

    parameters["kind"] : enum()
        Specifies the kind of a variable. One of  "integer", "float", "string",
        "boolean", or "enum"

        While the "kind" of a variable might be a numeric value, it may still have
        enumerated custom values meaningful to the user. For instance, if the parameter
        is a convergence criterion for an optimizer, custom values like "normal",
        "precise", etc, might be adequate. In addition, any parameter can be set to a
        variable of expression, indicated by having "$" as the first character in the
        field. For example, $OPTIMIZER_CONV.

    parameters["default_units"] : str
        The default units, used for resetting the value.

    parameters["enumeration"] : tuple
        A tuple of enumerated values.

    parameters["format_string"] : str
        A format string for "pretty" output.

    parameters["description"] : str
        A short string used as a prompt in the GUI.

    parameters["help_text"] : str
        A longer string to display as help for the user.

    See Also
    --------
    ConformerSearch, TkConformerSearch, ConformerSearch
    ConformerSearchParameters, Conformer SearchStep
    """

    parameters = {
        "method": {
            "default": "default",
            "kind": "enum",
            "enumeration": (
                "default",
                "systematic",
                "energy weighted",
                "genetic",
                "distance geometry",
            ),
            "format_string": "",
            "description": "Search method:",
            "help_text": "The algorithm to use for the conformer search.",
        },
        "forcefield": {
            "default": "MMFF94s",
            "kind": "enum",
            "enumeration": (
                "GAFF -- General Amber Force Field",
                "MMFF94s -- MMFF94s force field for minimization",
                "UFF -- Universal Force Field",
            ),
            "format_string": "",
            "description": "Forcefield:",
            "help_text": "The forcefield to use.",
        },
        "try next forcefield": {
            "default": "yes",
            "kind": "boolean",
            "default_units": "",
            "enumeration": ("yes", "no"),
            "format_string": "",
            "description": "On error, try next forcefield:",
            "help_text": (
                "If the current forcefield cannot handle the molecule, try the next "
                "one."
            ),
        },
        "n_conformers": {
            "default": 50,
            "kind": "integer",
            "default_units": "",
            "enumeration": tuple(),
            "format_string": "",
            "description": "Number of conformers:",
            "help_text": "The number of conformers to create.",
        },
        "energy cutoff": {
            "default": 25.0,
            "kind": "float",
            "default_units": "kJ/mol",
            "enumeration": tuple(),
            "format_string": "",
            "description": "Energy cutoff:",
            "help_text": "Ignore final conformers higher than this cutoff.",
        },
        "rmsd cutoff": {
            "default": 0.1,
            "kind": "float",
            "default_units": "",
            "enumeration": tuple(),
            "format_string": "",
            "description": "RMSD cutoff:",
            "help_text": (
                "Consider conformers with an RMSD less than this as duplicates."
            ),
        },
        "n_steps": {
            "default": 5000,
            "kind": "integer",
            "default_units": "",
            "enumeration": tuple(),
            "format_string": "",
            "description": "Initial minimization max steps:",
            "help_text": "The maximum number of minimization steps to run.",
        },
        "n_conformer_steps": {
            "default": 250,
            "kind": "integer",
            "default_units": "",
            "enumeration": tuple(),
            "format_string": "",
            "description": "Conformer minimization max steps:",
            "help_text": (
                "The maximum number of minimization steps to run on the conformers."
            ),
        },
        "results": {
            "default": {},
            "kind": "dictionary",
            "default_units": "",
            "enumeration": tuple(),
            "format_string": "",
            "description": "results",
            "help_text": "The results to save to variables or in tables.",
        },
    }

    def __init__(self, defaults={}, data=None):
        """
        Initialize the parameters, by default with the parameters defined above

        Parameters
        ----------
        defaults: dict
            A dictionary of parameters to initialize. The parameters
            above are used first and any given will override/add to them.
        data: dict
            A dictionary of keys and a subdictionary with value and units
            for updating the current, default values.

        Returns
        -------
        None
        """

        logger.debug("ConformerSearchParameters.__init__")

        super().__init__(
            defaults={
                **ConformerSearchParameters.parameters,
                **seamm.standard_parameters.structure_handling_parameters,
                **defaults,
            },
            data=data,
        )

        # Do any local editing of defaults
        tmp = self["system name"]
        tmp._data["enumeration"] = ["conformer {number}", *tmp.enumeration]
        tmp.default = "conformer {number}"

        tmp = self["configuration name"]
        tmp._data["enumeration"] = ["conformer {number}", *tmp.enumeration]
        tmp.default = "conformer {number}"

        tmp = self["structure handling"]
        tmp.default = "Create a new configuration"
