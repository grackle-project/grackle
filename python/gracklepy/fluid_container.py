########################################################################
#
# Grackle python fluid container
#
#
# Copyright (c) Enzo/Grackle Development Team. All rights reserved.
#
# Distributed under the terms of the Enzo Public Licence.
#
# The full license is in the file LICENSE, distributed with this
# software.
########################################################################

import numpy as np
from unyt import unyt_array

from functools import cached_property
import warnings

from gracklepy.grackle_wrapper import \
    calculate_cooling_time, \
    calculate_gamma, \
    calculate_pressure, \
    calculate_temperature, \
    calculate_dust_temperature, \
    solve_chemistry

from gracklepy.utilities.misc import \
    issue_deprecation_warning

from gracklepy.utilities.physical_constants import \
    mass_hydrogen_cgs

# approximate masses of each "element" we follow
# TODO: use values returned by my_chemistry._experimental_nuclide_mass_factors
_element_masses = {
    "H": 1,
    "D": 2,
    "He": 4,
    "C": 12,
    "O": 16,
    "Mg": 24,
    "Al": 27,
    "Si": 28,
    "S": 32,
    "Fe": 56,
    "e": 1,
    "metal": 16,
}

# Each species's nuclide composition and total mass is computed internally by
# grackle. It probably makes sense to try to provide that information directly
_species_info = {
    "HI": {"H": 1},
    "HII": {"H": 1},
    "HeI": {"He": 1},
    "HeII": {"He": 1},
    "HeIII": {"He": 1},
    "H2I": {"H": 2},
    "H2II": {"H": 2},
    "HM": {"H": 1},
    "DI": {"D": 1},
    "DII": {"D": 1},
    "HDI": {"H": 1, "D": 1},
    "DM": {"D": 1},
    "HDII": {"H": 1, "D": 1},
    "HeHII": {"He": 1, "H": 1},
    "CI": {"C": 1},
    "CII": {"C": 1},
    "COI": {"C": 1, "O": 1},
    "CO2I": {"C": 1, "O": 2},
    "OI": {"O": 1},
    "OHI": {"O": 1, "H": 1},
    "H2OI": {"H": 2, "O": 1},
    "O2I": {"O": 2},
    "SiI": {"Si": 1},
    "SiOI": {"Si": 1, "O": 1},
    "SiO2I": {"Si": 1, "O": 2},
    "CHI": {"C": 1, "H": 1},
    "CH2I": {"C": 1, "H": 2},
    "COII": {"C": 1, "O": 1},
    "OII": {"O": 1},
    "OHII": {"O": 1, "H": 1},
    "H2OII": {"H": 1, "O": 1},
    "H3OII": {"H": 3, "O": 1},
    "O2II": {"O": 2},
    "e": {"e": 1},
    "metal": {"metal": 1},
}

_species_masses = {
    spec: sum([_element_masses[el] * num
               for el, num in info.items()])
    for spec, info in _species_info.items()
}

_deprecations = {
    "metal": "metal_density",
    "dust": "dust_density",
    "HI": "HI_density",
    "HII": "HII_density",
    "HeI": "HeI_density",
    "HeII": "HeII_density",
    "HeIII": "HeIII_density",
    "de": "e_density",
    "H2I": "H2I_density",
    "H2II": "H2II_density",
    "HM": "HM_density",
    "DI": "DI_density",
    "DII": "DII_density",
    "HDI": "HDI_density",
    "energy": "internal_energy",
    "x-velocity": "x_velocity",
    "y-velocity": "y_velocity",
    "z-velocity": "z_velocity",
    "mu": "mean_molecular_weight",
    "nH": "H_nuclei_density",
}

_base_densities = ["density"]
_base_extra_fields = \
  ["internal_energy",
   "x_velocity",
   "y_velocity",
   "z_velocity"]

# These are fields calculated using Grackle functions
# and thus arrays must be allocated for them
_calculated_fields = \
  ["cooling_time",
   "dust_temperature",
   "gamma",
   "pressure",
   "temperature"]

# these are fields that are currently tracked inside of the grackle_field_data
# struct that are computed as a side effect of invoking Grackle's functions.
# -> in the near future, these fields will ALL be removed and will be directly
#    computed by a grackle cease to function in this manner
_indirectly_calculated_fields = {
    "MgSiO3_dust_temperature" : "calculate_dust_temperature",
    "AC_dust_temperature" : "calculate_dust_temperature",
    "SiM_dust_temperature" : "calculate_dust_temperature",
    "FeM_dust_temperature" : "calculate_dust_temperature",
    "Mg2SiO4_dust_temperature" : "calculate_dust_temperature",
    "Fe3O4_dust_temperature" : "calculate_dust_temperature",
    "SiO2_dust_temperature" : "calculate_dust_temperature",
    "MgO_dust_temperature" : "calculate_dust_temperature",
    "FeS_dust_temperature" : "calculate_dust_temperature",
    "Al2O3_dust_temperature" : "calculate_dust_temperature",
    "ref_org_dust_temperature" : "calculate_dust_temperature",
    "vol_org_dust_temperature" : "calculate_dust_temperature",
    "H2O_ice_dust_temperature" : "calculate_dust_temperature"
}

# These are calculated by the FluidContainer as
# combinations of other fields. They do not
# require pre-allocated memory.
_fc_calculated_fields = \
  ["cooling_rate",
   "mean_molecular_weight"]

# controlled by primordial_chemistry parameter
_primordial_chemistry_densities = {0: _base_densities}
_primordial_chemistry_densities[1] = \
  _primordial_chemistry_densities[0] + \
  ["HI_density",
   "HII_density",
   "HeI_density",
   "HeII_density",
   "HeIII_density",
   "e_density"]
_primordial_chemistry_densities[2] = \
  _primordial_chemistry_densities[1] + \
  ["H2I_density",
   "H2II_density",
   "HM_density"]
_primordial_chemistry_densities[3] = \
  _primordial_chemistry_densities[2] + \
  ["DI_density",
   "DII_density",
   "HDI_density"]
_primordial_chemistry_densities[4] = \
  _primordial_chemistry_densities[3] + \
  ["DM_density",
   "HDII_density",
   "HeHII_density"]


def _required_nuclides(my_chemistry):
    """
    Return the names of all the elements that we are following in an atomic
    state in some form, either as individual ions or as the entire element.
    """
    # todo: it would be nice to directly query grackle for this information
    elements = ()
    if my_chemistry.primordial_chemistry > 0:
        elements += ("H", "He")
    if my_chemistry.primordial_chemistry > 2:
        elements += ("D",)
    if my_chemistry.metal_chemistry > 0:
        elements += ("C", "O", "Si")
    if my_chemistry.dust_species > 0:
        elements += ("Mg",)
    if my_chemistry.dust_species > 1:
        elements += ("Al", "S", "Fe")
    return elements

def _ordered_inject_pathway_yield_densities(my_chemistry):
    """
    Returns the names of metal yield density field names for each injection
    pathway (if any) in the appropriate order
    """
    inject_path_names = my_chemistry._inj_path_field_names()

    # perform a few sanity checks:
    # - these checks should really be handled while initializing chemistry_data,
    #   (by the core Grackle library) but we are preserving the checks for now
    if my_chemistry.metal_chemistry > 0:
        if (my_chemistry.multi_metals != 0) and (my_chemistry.multi_metals != 1):
            raise ValueError("multi_metals must be either 0 or 1.")
        elif len(inject_path_names) == 0:
            raise AssertionError(
                "Something is very wrong. There should be at least one injection "
                "pathway yield field why metal_chemistry > 0"
            )
    return inject_path_names

_base_radiation_transfer_fields = ["RT_heating_rate"]

def _ordered_dyn_metalsp_densities(my_chemistry):
    """
    Returns the names of dynamically evolved dust species density field names
    (if any) in the appropriate order
    """
    return my_chemistry._dyn_metalsp_density_field_names()

def _ordered_dyn_dustsp_densities(my_chemistry):
    """
    Returns the names of dynamically evolved dust species density field names
    (if any) in the appropriate order
    """
    return my_chemistry._dyn_dustsp_density_field_names()

def _required_density_fields(my_chemistry):
    my_fields = \
      _primordial_chemistry_densities[my_chemistry.primordial_chemistry].copy() + \
      _ordered_dyn_metalsp_densities(my_chemistry)
    if my_chemistry.metal_cooling == 1:
        my_fields.append("metal_density")
    if my_chemistry.use_dust_density_field == 1:
        my_fields.append("dust_density")
    if my_chemistry.dust_chemistry == 2:
        # todo: why does hoisting the next line out of the if-statement cause
        #       causes test-failures?
        # -> I think it's because metal_chemistry=1 currently uses inject
        #    pathways (for make_consistent)
        my_fields.extend(_ordered_inject_pathway_yield_densities(my_chemistry))
    my_fields.extend(_ordered_dyn_dustsp_densities(my_chemistry))
    return my_fields

def _required_radiation_transfer_fields(my_chemistry):
    my_fields = _base_radiation_transfer_fields.copy()
    return my_fields

def _required_photo_rate_fields(my_chemistry):
    return my_chemistry._external_rad_rxn_rate_field_names()

def _required_extra_fields(my_chemistry):
    my_fields = _base_extra_fields.copy()
    if my_chemistry.use_volumetric_heating_rate == 1:
        my_fields.append("volumetric_heating_rate")
    if my_chemistry.use_specific_heating_rate == 1:
        my_fields.append("specific_heating_rate")
    if my_chemistry.use_temperature_floor == 2:
        my_fields.append("temperature_floor")
    if my_chemistry.use_radiative_transfer == 1:
        my_fields.extend(_required_radiation_transfer_fields(my_chemistry))
    if my_chemistry.H2_self_shielding == 2:
        my_fields.append("H2_self_shielding_length")
    if my_chemistry.use_isrf_field == 1:
        my_fields.append("isrf_habing")
    my_fields.extend(_required_photo_rate_fields(my_chemistry))
    return my_fields

def _required_calculated_fields(my_chemistry):
    my_fields = _calculated_fields.copy()
    # todo: maybe we only conditionally include dust_temperature if
    #       my_chemistry.dust_chemistry == 1? We certainly don't want it if
    #       we have temperatures for each dust-species...

    if my_chemistry.dust_chemistry == 2 and my_chemistry.dust_species > 0:
        my_fields.extend(
            f"{dustsp_dens_name[:-13]}_dust_temperature"
            for dustsp_dens_name in _ordered_dyn_dustsp_densities(my_chemistry)
        )
    return my_fields

def _photo_units(my_chemistry):
    return 1 / my_chemistry.time_units


_field_units = {
    "H2_self_shielding_length": ("length_units", "cm"),
    "RT_heating_rate": (None, "erg/s"),
    "HI_ionization_rate": (_photo_units, "1/s"),
    "HeII_ionization_rate": (_photo_units, "1/s"),
    "HeI_ionization_rate": (_photo_units, "1/s"),
    "HM_detachment_rate": (_photo_units, "1/s"),
    "H2II_dissociation_rate": (_photo_units, "1/s"),
    "H2I_ionization_rate": (_photo_units, "1/s"),
    "H2II_dissociative_ionization_rate": (_photo_units, "1/s"),
    "H2I_dissociation_rate": (_photo_units, "1/s"),
    "CI_ionization_rate": (_photo_units, "1/s"),
    "OI_ionization_rate": (_photo_units, "1/s"),
    "COI_dissociation_rate": (_photo_units, "1/s"),
    "OHI_dissociation_rate": (_photo_units, "1/s"),
    "H2OI_dissociation_rate": (_photo_units, "1/s"),
    "cooling_rate": (None, "erg*cm**3/s"),
    "cooling_time": ("time_units", "s"),
    "dust_temperature": (None, "K"),
    "gamma": (None, ""),
    "internal_energy": ("energy_units", "erg/g"),
    "isrf_habing": (None, ""),
    "mean_molecular_weight": (None, ""),
    "pressure":  ("pressure_units", "dyne/cm**2"),
    "specific_heating_rate": (None, "erg/s/g"),
    "temperature": (None, "K"),
    "temperature_floor": (None, "K"),
    "time": ("time_units", "s"),
    "volumetric_heating_rate": (None, "erg/s/cm**3"),
    "x_velocity": ("velocity_units", "cm/s"),
    "y_velocity": ("velocity_units", "cm/s"),
    "z_velocity": ("velocity_units", "cm/s"),
}

def _shape_arg_has_integer_type(arg) -> bool:
    # checks if arg has a type that `np.zeros` would both accept for the shape
    # argument and be interpretted as a scalar integer
    # -> note: np.zeros raises TypeError for values of `True` or `3.`
    if isinstance(arg, int):
        return True
    tmp = np.asarray(arg)
    return tmp.ndim == 0 and np.issubdtype(tmp.dtype, np.integer)

class FluidContainer(dict):
    def __init__(self, chemistry_data, n_vals, dtype="float64",
                 itype="int64"):
        if not chemistry_data._is_initialized():
            raise ValueError("chemistry_data must be initialized")
        super(FluidContainer, self).__init__()
        self.dtype = dtype
        self.chemistry_data = chemistry_data
        if not _shape_arg_has_integer_type(n_vals):
            raise TypeError(f"expected n_vals to be an integer, got {n_vals!r}")
        elif n_vals <= 0:
            raise ValueError("a non-positive n_vals is not allowed")
        else:
            self.n_vals = int(n_vals)

        # first we'll allocate packs of fields that the grackle solver expects
        # to be specified in a particular order
        # -> the choice to allocate these fields in contiguous 2d numpy arrays
        #    is purely done out of convenience (this is *NOT* a requirement of
        #    the core grackle solver)
        # -> care is taken so that this works even if there are 0 fields in a
        #    field_pack
        pairs = [
            ("_dyn_metalsp_density_arrays",
             _ordered_dyn_metalsp_densities(chemistry_data)),
            ("_dyn_dustsp_density_arrays", self._ordered_dyn_dustsp_densities),
            ("_inj_path_density_arrays",
             self.inject_pathway_density_yield_fields),
            ("_rad_rxn_rates", _required_photo_rate_fields(chemistry_data))
        ]
        for attr_name, fields_in_pack in pairs:
            _shape = (len(fields_in_pack), self.n_vals)
            arr = np.zeros(shape=_shape, dtype=self.dtype)
            for i, field_name in enumerate(fields_in_pack):
                self[field_name] = arr[i, :]
            setattr(self, attr_name, arr)

        # now, we allocate all other fields
        for field in self.input_fields + _required_calculated_fields(chemistry_data):
            if field in self:
                continue
            self._setup_fluid(field)

    def __getitem__(self, key):
        if key in _deprecations:
            new_field = _deprecations[key]
            warn = f"The {key} field is deprecated and will be removed in " + \
              f"Gracklepy 1.1. Use {new_field} instead."
            issue_deprecation_warning(warn)
            return self[new_field]

        return super().__getitem__(key)

    def _setup_fluid(self, fluid_name):
        self[fluid_name] = np.zeros(self.n_vals, self.dtype)

    @cached_property
    def _ordered_dyn_dustsp_densities(self):
        return _ordered_dyn_dustsp_densities(self.chemistry_data)

    @property
    def cooling_units(self):
        warn = "The cooling_units attribute is deprecated and will be " +\
          "removed in Gracklepy 1.1. Use chemistry_data.cooling_units instead."
        issue_deprecation_warning(warn)
        return self.chemistry_data.cooling_units

    @property
    def density_fields(self):
        return _required_density_fields(self.chemistry_data)

    @property
    def nuclides(self):
        return _required_nuclides(self.chemistry_data)

    @property
    def inject_pathway_density_yield_fields(self):
        # the order of returned fields is significant
        return _ordered_inject_pathway_yield_densities(self.chemistry_data)

    @property
    def input_fields(self):
        return _required_extra_fields(self.chemistry_data) + \
          self.density_fields

    @property
    def all_fields(self):
        return self.input_fields + \
          _required_calculated_fields(self.chemistry_data) + \
          _fc_calculated_fields

    def calculate_hydrogen_number_density(self):
        warn = "calculate_hydrogen_number_density is deprecated and will " + \
          "be removed in Gracklepy 1.1. Use calculate_nuclei_density(\"H\") " + \
          "instead."
        issue_deprecation_warning(warn)
        self.calculate_nuclei_density("H")
        self["nH"] = self["H_nuclei_density"]

    def calculate_nuclei_density(self, element):
        """
        Calculate the number density of all nuclei of a given element.

        The result will be the total mass density of that element divided
        by its atomic mass. It will be stored in an entry in the
        FluidContainer named <element>_nuclei_density.

        Parameters
        ----------
        element : string
            The element in question.

        Examples
        --------
        >>> fc.calculate_nuclei_density("H")
        >>> print (fc["H_nuclei_density"])
        """
        if element not in _element_masses:
            raise ValueError(f"{element} not supported.")

        my_chemistry = self.chemistry_data
        if my_chemistry.primordial_chemistry == 0:
            rho = self["density"].copy()
            if my_chemistry.metal_cooling:
                rho -= self["metal_density"]
            if element == "H":
                rho *= my_chemistry.HydrogenFractionByMass
            elif element == "He":
                rho *= (1 - my_chemistry.HydrogenFractionByMass)
            else:
                raise ValueError(
                    f"{element} not supported for primordial_chemistry = 0.")

            self[f"{element}_nuclei_density"] = rho * my_chemistry.density_units / \
              mass_hydrogen_cgs
            return

        rho = np.zeros(self.n_vals, self.dtype)
        for spec in _species_info:
            field = f"{spec}_density"
            if field not in self:
                continue
            for my_el, my_num in _species_info[spec].items():
                if my_el != element:
                    continue
                rho += self[field] * my_num * _element_masses[my_el] / \
                  _species_masses[spec]
        self[f"{element}_nuclei_density"] = rho / _element_masses[element] * \
          my_chemistry.density_units / mass_hydrogen_cgs

    def calculate_mean_molecular_weight(self):
        """
        Calculate mean molecular weight.

        Examples
        --------
        >>> fc.calculate_mean_molecular_weight()
        >>> print (fc["mean_molecular_weight"])
        """

        # If energy has been set, calculate mu from the energy
        if not (self["internal_energy"] == 0).all():
            self.calculate_temperature()
            self.calculate_gamma()
            self["mean_molecular_weight"] = self["temperature"] / \
                (self["internal_energy"] * (self["gamma"] - 1.) *
                 self.chemistry_data.temperature_units)
            return
            
        # Default to mu=1
        self["mean_molecular_weight"] = np.ones_like(self["internal_energy"])

        if self.chemistry_data.primordial_chemistry == 0:
            return # mu=1

        n = np.zeros(self.n_vals, self.dtype)
        for field in self.density_fields:
            if field in ["density", "dust_density"]:
                continue
            spec = field[:-8]
            if spec not in _species_masses:
                continue
            n += self[field] / _species_masses[spec]
        if (n == 0).any():
            warnings.warn("FluidContainer object has zero densities. "
                          "Cannot calculate a proper mean molecular weight.")
            return

        self["mean_molecular_weight"] = self["density"] / n

    def calculate_cooling_rate(self):
        """
        Calculate the cooling rate in units of erg s^-1 cm^+3.

        Examples
        --------
        >>> fc.calculate_cooling_rate()
        >>> print (fc["cooling_rate"])
        """
        self.calculate_cooling_time()

        my_chemistry = self.chemistry_data
        density_proper = self["density"] / \
            (my_chemistry.a_units *
             my_chemistry.a_value)**(3*my_chemistry.comoving_coordinates)

        cooling_rate = my_chemistry.cooling_units * self["internal_energy"] / \
          self["cooling_time"] / density_proper
        self["cooling_rate"] = cooling_rate

    def finalize_data(self, data=None):
        """
        Return field data as unyt_arrays with appropriate units.
        """

        if data is None:
            data = self
            all_fields = self.all_fields

            # for indirectly calculated fields, we get more than one field from a call.
            # keep a list of what we've called so we don't have to call them again.
            called = []

            # call all calculate functions
            for field in _required_calculated_fields(self.chemistry_data) + \
              _fc_calculated_fields:

                if field in _indirectly_calculated_fields:
                    field_name = _indirectly_calculated_fields[field]
                else:
                    field_name = f"calculate_{field}"

                func = getattr(self, field_name, None)
                if func is None:
                    raise RuntimeError(f"No function for calculating {field}.")

                if field_name not in called:
                    func()
                    called.append(field_name)

        else:
            all_fields = data.keys()

        my_chemistry = self.chemistry_data

        output_data = {}
        for field in all_fields:
            if field in self.density_fields:
                conv = my_chemistry.density_units
                units = "g/cm**3"
            else:
                conv, units = _field_units.get(field, (None, ""))
                if conv is None:
                    conv = 1
                elif callable(conv):
                    conv = conv(my_chemistry)
                else:
                    conv = getattr(my_chemistry, conv)
            output_data[field] = unyt_array(data[field].copy() * conv, units)

        return output_data

    def calculate_cooling_time(self):
        calculate_cooling_time(self)

    def calculate_gamma(self):
        calculate_gamma(self)

    def calculate_pressure(self):
        calculate_pressure(self)

    def calculate_temperature(self):
        calculate_temperature(self)

    def calculate_dust_temperature(self):
        # should this be refactored to only compute a single dust temperature
        # at a time?
        if self.chemistry_data.dust_chemistry == 0:
            return None  # nothing for us to do!
        dustsp_dens_names = self._ordered_dyn_dustsp_densities
        if dustsp_dens_names:
            for i, dustsp_dens_name in enumerate(dustsp_dens_names):
                # strip off the "_density" suffix
                dustsp_name = dustsp_dens_name[:-8]
                calculate_dust_temperature(self, f"{dustsp_name}_temperature", i)
        else:
            calculate_dust_temperature(self, "dust_temperature", 0)

    def solve_chemistry(self, dt):
        solve_chemistry(self, dt)
