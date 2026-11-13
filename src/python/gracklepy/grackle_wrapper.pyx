########################################################################
#
# Python Grackle wrapper
#
#
# Copyright (c) 2013, Enzo/Grackle Development Team.
#
# Distributed under the terms of the Enzo Public Licence.
#
# The full license is in the file LICENSE, distributed with this 
# software.
########################################################################

import copy
import weakref
import sys
from types import MappingProxyType
from typing import Any
from gracklepy.utilities.physical_constants import \
    boltzmann_constant_cgs, \
    mass_hydrogen_cgs

from libc.limits cimport INT_MAX
from libc.stdint cimport int64_t
from libc.stdlib cimport malloc, free
from .grackle_defs cimport *
import numpy as np

# define a set of rate-related properties that the chemistry_data extension
# type must support as attributes:
# - historically, these rates have been accessible regardless of whether a
#   chemistry solver class has been defined to use them.
# - in the near future, the _rate_mapping_access machinery may lose the ability
#   to access rate buffers that are not being actively used
# - we will use this set to ensure that these types remain accessible
_legacy_rate_attrs = frozenset(
    [
        "k1", "k2", "k3", "k4", "k5", "k6", "k7", "k8", "k9", "k10", "k11",
        "k12", "k13", "k14", "k15", "k16", "k17", "k18", "k19", "k20", "k21",
        "k22", "k23", "k50", "k51", "k52", "k53", "k54", "k55", "k56", "k57",
        "k58", "k13dd",
        # radiative rates:
        "k24", "k25", "k26", "k27", "k28", "k29", "k30", "k31",

        # A question for another time (before releasing Grackle 3.5):
        # - do we want to provide an alternative approach for people to query
        #   rates? (like a method or function?)
        #   - If so, then maybe we don't the following to be attributes of
        #     chemistry_data
        # - for now, they are accessible as attributes of chemistry_data

        # 15 species rates (with DM, HDII, HeHII)
        "k125", "k129", "k130", "k131", "k132", "k133", "k134", "k135", "k136",
        "k137", "k148", "k149", "k150", "k151", "k152", "k153",
        # metal species rates:
        "kz15", "kz16", "kz17", "kz18", "kz19", "kz20", "kz21", "kz22", "kz23",
        "kz24", "kz25", "kz26", "kz27", "kz28", "kz29", "kz30", "kz31", "kz32",
        "kz33", "kz34", "kz35", "kz36", "kz37", "kz38", "kz39", "kz40", "kz41",
        "kz42", "kz43", "kz44", "kz45", "kz46", "kz47", "kz48", "kz49", "kz50",
        "kz51", "kz52", "kz53", "kz54",
    ]
)

cdef class chemistry_data:
    cdef _wrapped_c_chemistry_data data
    cdef c_chemistry_data_storage rates
    cdef c_code_units units
    # the chemistry_data extension type forwards accesses of various rates (at
    # the moment it only a subset of all rates) to instances of this object
    cdef _rate_mapping_access _rate_map
    # When self.rates is uninitialized, the following is set to None. When
    # self.initialize() is called, the following is set to a deepcopy of the
    # instance of data from that moment in time. We do this because:
    # - we need the unalterred copy of self.data for deallocation of self.rates
    # - we need to let users mutate values stored in data at any time (for
    #   backwards compatibility)
    cdef object data_copy_from_init

    # ensure that weak references can be made to instances of this type
    cdef object __weakref__

    def __cinit__(self):
        self.data = _wrapped_c_chemistry_data()
        self._rate_map = _rate_mapping_access.from_ptr(&self.rates, weakref.ref(self))
        self.data_copy_from_init = None

    def _is_initialized(self):
        return self.data_copy_from_init is not None

    cdef void _try_uninitialize(self):
        if not self._is_initialized():
            return # nothing to uninitialize

        c_local_free_chemistry_data(
            &((<_wrapped_c_chemistry_data?>self.data_copy_from_init).data),
            &self.rates)

        self.data_copy_from_init = None

    def __del__(self):
        # only called in Python>=3.4 (in earlier versions, there will be a data
        # leak). We define this instead of __dealloc__ to ensure that
        # self.data_copy_from_init is still in a valid state
        self._try_uninitialize()

    def initialize(self):
        self._try_uninitialize() # if self.rates was already initialized,
                                 # uninitialize it to avoid a memory leak
        ret =  local_initialize_chemistry_data(&self.data.data, &self.rates,
                                               &self.units)
        if ret is None:
            raise RuntimeError("Error initializing chemistry")

        # store a deepcopy of self.data to be used to deallocate self.rates
        # later. It's important that we do this AFTER initializing self.rates
        # because self.data may be mutated within that function
        self.data_copy_from_init = copy.deepcopy(self.data)

        return ret

    def set_velocity_units(self):
        set_velocity_units(&self.units)

    def get_velocity_units(self):
        return get_velocity_units(&self.units)

    def _unsafe_get_rate_map(self):
        # this only exists for debugging purposes. It is extremely unsafe
        # -> you can end up with accesses to dangling you try to use the
        #    returned object after `self` goes out of scope
        return self._rate_map

    def __getattr__(self, name):
        # This has been implemented to maintain backwards compatibility.
        #
        # it is only called whan an attribute can't be found through the normal
        # mechanism (it tries to retrievename from self.data or self.rate_map)
        try:
            return self.data[name] # case where name specifies a parameter
        except KeyError:
            pass

        if name in _legacy_rate_attrs:
            return self._rate_map.get(name)

        # this method is expected to raise AttributeError when it fails
        raise AttributeError(
            f"'{type(self).__name__}' object has no attribute '{name}'"
        )

    def __setattr__(self, name, value):
        # This has been implemented to maintain backwards compatibility. This
        # performs attribute assignment. It first tries to perform normal
        # attribute assignment. If that fails, try to update a value contained
        # by self.data
        #
        # Unlike with normal class objects, we can't just call
        # super(chemistry_dat, self).__setattr__(name, value) to get default
        # behavior. For extension classes, we need to manually implement the
        # default behavior of __setattr__
        #
        # in CPython, the default behavior of __setattr__ is implemented by
        # PyObject_GenericSetAttr (https://docs.python.org/3/c-api/object.html)
        #
        # For insight into how we implement this behavior, we can look to the
        # python equivalent for PyObject_GenericGetAttr that is described at
        # https://docs.python.org/3/howto/descriptor.html?highlight=descriptor%20howto#invocation-from-an-instance

        # first, check for for a data descriptor (like a property) matching
        # name in the dictionary of classes in the object’s MRO. If present, we
        # modify it instead of other attributes
        for base in type(self).__mro__:
            cls_var = vars(base).get(name, None)
            if cls_var is None:
                continue
            descr_setter = getattr(type(cls_var), '__set__', None)
            if descr_setter is not None:
                descr_setter(cls_var, self, value)
                return # early exit

        # normally, we would now check self.__dict__ for an attribute
        # called name, but that's not applicable for this class

        # finally we add our custom logic:
        try:
            self.data[name] = value
            return # early exit
        except KeyError:
            pass

        if name in _legacy_rate_attrs:
            try:
                self._rate_map[name] = value
                return # early exit
            except KeyError:
                raise AttributeError(
                    f"attribute '{name}' of '{type(self).__name__}' can't be "
                    "mutated under the current configuration"
                ) from None

        raise AttributeError(
            f"'{type(self).__name__}' object has no attribute '{name}'"
        )

    def _inj_path_field_names(self) -> list[str]:
        """Return the expected inject path field names for current configuration
        """
        return _query_field_names(&self.rates, GR_FIELD_CAT_INJ_PATHWAY,
                                  "inject path fields")

    def _external_rad_rxn_rate_field_names(self) -> list[str]:
        """Return the expected radiation reaction rate field names for
        current configuration
        """
        return _query_field_names(&self.rates, GR_FIELD_CAT_EXT_RAD_RXNRATE,
                                  "external radiation reaction rate fields")

    def _experimental_nuclide_gas_inj_path_yields(
        self
    ) -> MappingProxyType[str, np.ndarray]:
        """
        Just like ``_experimental_grain_inj_path_yields`` except that it
        returns yield-fractions for the gas-phase components of each
        relevant metal nuclide (rather than yield fractions for grain
        species).

        Note
        ----
        See the docstring for ``_experimental_grain_inj_path_yields`` for a
        discussion of how we might want to modify the interface for accessing
        this information before stabilizing the API.
        """
        return _get_inj_path_yield_map(self._rate_map, "inject_path_gas_yield_frac.")

    def _experimental_grain_inj_path_yields(
        self
    ) -> MappingProxyType[str, np.ndarray]:
        """
        A helper method that returns a dictionary of grain-species yields
        expected by each modelled injection pathway (if there are any). This
        is **ONLY** meaningful when using the multi-grain species dust model.

        This method returns an immutable mapping that maps the name of each
        relevant grain-species to a 1D array of yield fractions of that
        species. In a given array, element ``i`` corresponds to the initial
        yield assumed for the injection pathway specified by
        ``FluidContainer.inject_pathway_density_yield_fields[i]``.

        Note
        ----
        While we must make this information available in order to properly
        make use of the multi-grain species dust models (as consistently as
        possible), we are still experimenting with how best to do this.

        Before we stabilize the API for accessing this information:

        - we may want to consider replacing both this method and the
          ``_experimental_nuclide_gas_inj_path_yields`` method, with a single
          method that instead returns a dataclass that holds the information
          currently returned by the existing methods. This has a couple of
          appealing properites:
          1. all injection pathway information is only used in a very small
             subset of Grackle configurations. It makes logical sense to
             return all of this information together at once (plus, we could
             return `None` if the information isn't defined)
          2. if we ever wanted to expose additional injection pathway
             information to end-users (like the initial size moments assumed
             by each pathway for each grain-species), it would be a logical
             place to group the information

        - alternatively, we may want to get rid of special methods for curating
          this information and instead provide an interface to the
          query-machinery that mirrors the C-interface and require python users
          to use that same interface:
          - In the long term, I think that this would be a lot better
            (especially if we make this the preferred way to access all rate
            info like k1, k2, ...).
          - But, in the shorter term, this requires us to make a bunch of final
            decisions about the interface.
          - If we do this, I think we may want to first shift from using
            single-string keys to a key consisting of a string-pair. This
            could plausibly make a more ergonomic interface

        - we also need to decide on whether we want to make this information
          mutable. Currently, we don't support any mutations. I don't actually
          think this is an issue since we're moving towards using HDF5 files
          for configuring this information
        """
        return _get_inj_path_yield_map(self._rate_map, "inject_path_grain_yield_frac.")

    def _experimental_nuclide_proton_counts(
        self
    ) -> MappingProxyType[str, float]:
        """
        A helper method that returns a immutable mapping between nuclide
        symbols and the number of protons.

        Note
        ----
        While we make this information available in order to properly
        initialize test problems, we are still experimenting with how best to
        provide this information (e.g. rather than directly provide information
        about nuclide symbols, it may be better to provide information about
        the actual modelled species
        """
        # we explicitly coerce values to an int since the number of protons is
        # always an integer (the ratequery machinery reports the info as double
        # precision floats merely because that was convenient)
        return _get_nuclide_symbol_map(self._rate_map, "n_proton", val_coerce_fn=int)

    def _experimental_nuclide_mass_factors(
        self
    ) -> MappingProxyType[str, float]:
        """
        A helper method that returns a immutable mapping between nuclide
        symbols and the mass_factor.

        Note
        ----
        While we make this information available in order to properly
        initialize test problems, we are still experimenting with how best to
        provide this information (e.g. rather than directly provide information
        about nuclide symbols, it may be better to provide information about
        the actual modelled species
        """
        return _get_nuclide_symbol_map(self._rate_map, "mass_factor")

    def _experimental_nuclide_mass_dalton(
        self
    ) -> MappingProxyType[str, float]:
        """
        A helper method that returns a immutable mapping between nuclide
        symbols and the associated mass in daltons (aka unified mass units).

        Note
        ----
        While we make this information available in order to properly
        initialize test problems, we are still experimenting with how best to
        provide this information (e.g. rather than directly provide information
        about nuclide symbols, it may be better to provide information about
        the actual modelled species
        """
        return _get_nuclide_symbol_map(self._rate_map, "mass_dalton")


    property h2dust:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins*self.NumberOfDustTemperatureBins]>(<double*> self.rates.h2dust)
            return np.asarray(memview)

    property n_cr_n:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.n_cr_n)
            return np.asarray(memview)

    property n_cr_d1:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.n_cr_d1)
            return np.asarray(memview)

    property n_cr_d2:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.n_cr_d2)
            return np.asarray(memview)

    property ceHI:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ceHI)
            return np.asarray(memview)

    property ceHeI:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ceHeI)
            return np.asarray(memview)

    property ceHeII:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ceHeII)
            return np.asarray(memview)

    property ciHI:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ciHI)
            return np.asarray(memview)

    property ciHeI:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ciHeI)
            return np.asarray(memview)

    property ciHeIS:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ciHeIS)
            return np.asarray(memview)
    
    property ciHeII:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.ciHeII)
            return np.asarray(memview)

    property reHII:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.reHII)
            return np.asarray(memview)

    property reHeII1:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.reHeII1)
            return np.asarray(memview)

    property reHeII2:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.reHeII2)
            return np.asarray(memview)

    property reHeIII:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.reHeIII)
            return np.asarray(memview)

    property brem:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.brem)
            return np.asarray(memview)

    property comp:
        def __get__(self):
            return self.rates.comp
        def __set__(self, val):
            self.rates.comp = val

    property comp_xray:
        def __get__(self):
            return self.rates.comp_xray
        def __set__(self, val):
            self.rates.comp_xray = val
    
    property temp_xray:
        def __get__(self):
            return self.rates.temp_xray
        def __set__(self, val):
            self.rates.temp_xray = val

    property piHI:
        def __get__(self):
            return self.rates.piHI
        def __set__(self, val):
            self.rates.piHI = val

    property piHeI:
        def __get__(self):
            return self.rates.piHeI
        def __set__(self, val):
            self.rates.piHeI = val

    property piHeII:
        def __get__(self):
            return self.rates.piHeII
        def __set__(self, val):
            self.rates.piHeII = val

    property crsHI:
        def __get__(self):
            return self.rates.crsHI
        def __set__(self, val):
            self.rates.crsHI = val

    property crsHeI:
        def __get__(self):
            return self.rates.crsHeI
        def __set__(self, val):
            self.rates.crsHeI = val

    property crsHeII:
        def __get__(self):
            return self.rates.crsHeII
        def __set__(self, val):
            self.rates.crsHeII = val

    property hyd01k:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.hyd01k)
            return np.asarray(memview)

    property h2k01:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.h2k01)
            return np.asarray(memview)
    
    property vibh:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.vibh)
            return np.asarray(memview)

    property roth:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.roth)
            return np.asarray(memview)

    property rotl:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.rotl)
            return np.asarray(memview)
    
    property GP99LowDensityLimit:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GP99LowDensityLimit)
            return np.asarray(memview)

    property GP99HighDensityLimit:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GP99HighDensityLimit)
            return np.asarray(memview)

    property GAHI:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GAHI)
            return np.asarray(memview)
    
    property GAH2:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GAH2)
            return np.asarray(memview)

    property GAHe:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GAHe)
            return np.asarray(memview)

    property GAHp:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GAHp)
            return np.asarray(memview)

    property GAel:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.GAel)
            return np.asarray(memview)

    property H2LTE:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.H2LTE)
            return np.asarray(memview)
    
    property HDlte:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.HDlte)
            return np.asarray(memview)

    property HDlow:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.HDlow)
            return np.asarray(memview)

    property cieco:
        def __get__(self):
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.cieco)
            return np.asarray(memview)

    property gammah:
        def __get__(self):
            return self.rates.gammah
        def __set__(self, val):
            self.rates.gammah = val

    property regr:
        def __get__(self):
            if self.dust_chemistry < 1 or self.primordial_chemistry < 2:
                return 0
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.regr)
            return np.asarray(memview)

    property gamma_isrf:
        def __get__(self):
            return self.rates.gamma_isrf
        def __set__(self, val):
            self.rates.gamma_isrf = val

    property gas_grain:
        def __get__(self):
            if self.dust_chemistry < 1 or self.primordial_chemistry < 2:
                return 0
            cdef double[:] memview = <double[:self.NumberOfTemperatureBins]>(<double*> self.rates.gas_grain)
            return np.asarray(memview)

    property comoving_coordinates:
        def __get__(self):
            return self.units.comoving_coordinates
        def __set__(self, val):
            self.units.comoving_coordinates = val

    property density_units:
        def __get__(self):
            return self.units.density_units
        def __set__(self, val):
            self.units.density_units = val

    property length_units:
        def __get__(self):
            return self.units.length_units
        def __set__(self, val):
            self.units.length_units = val

    property time_units:
        def __get__(self):
            return self.units.time_units
        def __set__(self, val):
            self.units.time_units = val

    property velocity_units:
        def __get__(self):
            return self.units.velocity_units
        def __set__(self, val):
            self.units.velocity_units = val

    property a_units:
        def __get__(self):
            return self.units.a_units
        def __set__(self, val):
            self.units.a_units = val

    property a_value:
        def __get__(self):
            return self.units.a_value
        def __set__(self, val):
            self.units.a_value = val

    property temperature_units:
        def __get__(self):
            return get_temperature_units(&self.units)

    property cooling_units:
        def __get__(self):
            tbase1 = self.time_units
            if self.comoving_coordinates:
                xbase1 = self.length_units / \
                    (self.a_value * self.a_units)
                dbase1 = self.density_units * \
                    (self.a_value * self.a_units)**3
            else:
                xbase1 = self.length_units / \
                    self.a_units
                dbase1 = self.density_units * \
                    self.a_units**3

            coolunit = (self.a_units**5 * xbase1**2 *
                        mass_hydrogen_cgs**2) / (tbase1**3 * dbase1)
            return coolunit

    property energy_units:
        def __get__(self):
            return self.velocity_units**2

    property pressure_units:
        def __get__(self):
            return self.density_units * self.energy_units


cdef gr_float* get_field(object fc, object name) except? NULL:
    """
    Helper function to retrieve a field's pointer from a ``FluidContainer``

    Note
    ----
    This function signature informs cython that it needs to inject code every
    time this function is called to check whether a Python Exception was raised
    when function-call returns a ``NULL`` pointer. Exceptions can arise if a
    user accidently typed ``fc[k] = vals`` instead of ``fc[k][:] = vals``.
    """
    cdef object arr = fc.get(name, None)
    if arr is None:
        return NULL

    assert arr.size == fc.n_vals # sanity check
    cdef gr_float[::1] view = arr
    return <gr_float *> &view[0]

cdef void setup_field_subarray(gr_float **dst, gr_float[:, ::1] src):
    """
    Helper function to fill an array of pointers with rows of a 2D memoryview

    This is intended to set up members of the field_data struct that specify
    an array of pointers
    """
    cdef Py_ssize_t n_pathways = src.shape[0]
    cdef Py_ssize_t i
    for i in range(n_pathways):
        dst[i] = &src[i, 0]

cdef c_field_data setup_field_data(object fc, int[::1] buf,
                                   bint include_velocity) except *:
    """
    Helper function to setup an instance of the field_data struct. The
    returned struct is only valid during the lifetimes of fc and buf.
       - fc:  holds primary data used for setup
       - buf: a contiguous typed memoryview holding at least 7 elements.

    Note: The way this function is declared causes cython to generate code to
          check whether an Python Exception was raised every time this function
          gets called. The runtime overhead should be of minimal concern
    """
    # load grid size and check for error
    cdef Py_ssize_t grid_size = fc["density"].shape[0]
    if <Py_ssize_t>(INT_MAX) < grid_size:
        raise ValueError(
            ("FluidContainer stores {} values. This function is only valid "
             "for {} values or less").format(grid_size, int(INT_MAX))
        )

    # buf is used to hold memory for grid_dimension, grid_start & grid_end
    if buf.shape[0] < 7:
        raise ValueError("buf must hold at least 7 elements")

    # determine grid_dimension, grid_start and grid_end
    cdef int* grid_dimension = &buf[0]
    grid_dimension[0] = <int>(grid_size)

    buf[1:7] = 0 # initialize all remaining buffer values to zero
    cdef int* grid_start = &buf[1]
    cdef int* grid_end = &buf[4]
    grid_end[0] = <int>(grid_size) - 1

    # now initialize my_fields
    cdef c_field_data my_fields
    gr_initialize_field_data(&my_fields)
    my_fields.grid_rank = 1
    my_fields.grid_dimension = grid_dimension
    my_fields.grid_start = grid_start
    my_fields.grid_end = grid_end
    my_fields.grid_dx = -1

    my_fields.density = get_field(fc, "density")
    my_fields.internal_energy = get_field(fc, "internal_energy")
    if include_velocity:
        my_fields.x_velocity = get_field(fc, "x_velocity")
        my_fields.y_velocity = get_field(fc, "y_velocity")
        my_fields.z_velocity = get_field(fc, "z_velocity")

    my_fields.metal_density = get_field(fc, "metal_density")
    my_fields.dust_density = get_field(fc, "dust_density")

    my_fields.e_density = get_field(fc, "e_density")
    my_fields.HI_density = get_field(fc, "HI_density")
    my_fields.HII_density = get_field(fc, "HII_density")
    my_fields.HeI_density = get_field(fc, "HeI_density")
    my_fields.HeII_density = get_field(fc, "HeII_density")
    my_fields.HeIII_density = get_field(fc, "HeIII_density")

    my_fields.HM_density = get_field(fc, "HM_density")
    my_fields.H2I_density = get_field(fc, "H2I_density")
    my_fields.H2II_density = get_field(fc, "H2II_density")

    my_fields.DI_density = get_field(fc, "DI_density")
    my_fields.DII_density = get_field(fc, "DII_density")
    my_fields.HDI_density = get_field(fc, "HDI_density")

    my_fields.DM_density = get_field(fc, "DM_density")
    my_fields.HDII_density = get_field(fc, "HDII_density")
    my_fields.HeHII_density = get_field(fc, "HeHII_density")

    my_fields.CI_density = get_field(fc, "CI_density")
    my_fields.CII_density = get_field(fc, "CII_density")
    my_fields.COI_density = get_field(fc, "COI_density")
    my_fields.CO2I_density = get_field(fc, "CO2I_density")
    my_fields.OI_density = get_field(fc, "OI_density")
    my_fields.OHI_density = get_field(fc, "OHI_density")
    my_fields.H2OI_density = get_field(fc, "H2OI_density")
    my_fields.O2I_density = get_field(fc, "O2I_density")
    my_fields.SiI_density = get_field(fc, "SiI_density")
    my_fields.SiOI_density = get_field(fc, "SiOI_density")
    my_fields.SiO2I_density = get_field(fc, "SiO2I_density")
    my_fields.CHI_density = get_field(fc, "CHI_density")
    my_fields.CH2I_density = get_field(fc, "CH2I_density")
    my_fields.COII_density = get_field(fc, "COII_density")
    my_fields.OII_density = get_field(fc, "OII_density")
    my_fields.OHII_density = get_field(fc, "OHII_density")
    my_fields.H2OII_density = get_field(fc, "H2OII_density")
    my_fields.H3OII_density = get_field(fc, "H3OII_density")
    my_fields.O2II_density = get_field(fc, "O2II_density")

    my_fields.Mg_density = get_field(fc, "Mg_density")

    my_fields.Al_density = get_field(fc, "Al_density")
    my_fields.S_density = get_field(fc, "S_density")
    my_fields.Fe_density = get_field(fc, "Fe_density")

    my_fields.MgSiO3_dust_density = get_field(fc, "MgSiO3_dust_density")
    my_fields.AC_dust_density = get_field(fc, "AC_dust_density")

    my_fields.SiM_dust_density = get_field(fc, "SiM_dust_density")
    my_fields.FeM_dust_density = get_field(fc, "FeM_dust_density")
    my_fields.Mg2SiO4_dust_density = get_field(fc, "Mg2SiO4_dust_density")
    my_fields.Fe3O4_dust_density = get_field(fc, "Fe3O4_dust_density")
    my_fields.SiO2_dust_density = get_field(fc, "SiO2_dust_density")
    my_fields.MgO_dust_density = get_field(fc, "MgO_dust_density")
    my_fields.FeS_dust_density = get_field(fc, "FeS_dust_density")
    my_fields.Al2O3_dust_density = get_field(fc, "Al2O3_dust_density")

    my_fields.ref_org_dust_density = get_field(fc, "ref_org_dust_density")
    my_fields.vol_org_dust_density = get_field(fc, "vol_org_dust_density")
    my_fields.H2O_ice_dust_density = get_field(fc, "H2O_ice_dust_density")

    # copy over pointers to all (if any) injection pathway metal density fields
    # -> the data already has the order expected by the Grackle solver
    setup_field_subarray(
        dst=my_fields.inject_pathway_metal_density,
        src=fc._inj_path_density_arrays
    )

    my_fields.volumetric_heating_rate = get_field(fc, "volumetric_heating_rate")
    my_fields.specific_heating_rate = get_field(fc, "specific_heating_rate")
    my_fields.temperature_floor = get_field(fc, "temperature_floor")

    my_fields.RT_heating_rate = get_field(fc, "RT_heating_rate")

    my_fields.HI_ionization_rate = get_field(fc, "HI_ionization_rate")
    my_fields.HeII_ionization_rate = get_field(fc, "HeII_ionization_rate")
    my_fields.HeI_ionization_rate = get_field(fc, "HeI_ionization_rate")
    my_fields.HM_detachment_rate = get_field(fc, "HM_detachment_rate")
    my_fields.H2II_dissociation_rate = get_field(fc, "H2II_dissociation_rate")
    my_fields.H2I_ionization_rate = get_field(fc, "H2I_ionization_rate")
    my_fields.H2II_dissociative_ionization_rate = get_field(fc, "H2II_dissociative_ionization_rate")
    my_fields.H2I_dissociation_rate = get_field(fc, "H2I_dissociation_rate")
    my_fields.CI_ionization_rate = get_field(fc, "CI_ionization_rate")
    my_fields.OI_ionization_rate = get_field(fc, "OI_ionization_rate")
    my_fields.COI_dissociation_rate = get_field(fc, "COI_dissociation_rate")
    my_fields.OHI_dissociation_rate = get_field(fc, "OHI_dissociation_rate")
    my_fields.H2OI_dissociation_rate = get_field(fc, "H2OI_dissociation_rate")

    my_fields.H2_self_shielding_length = get_field(fc, "H2_self_shielding_length")
    my_fields.isrf_habing = get_field(fc, "isrf_habing")

    my_fields.SiM_dust_temperature = get_field(fc, "SiM_dust_temperature")
    my_fields.FeM_dust_temperature = get_field(fc, "FeM_dust_temperature")
    my_fields.Mg2SiO4_dust_temperature = get_field(fc, "Mg2SiO4_dust_temperature")
    my_fields.MgSiO3_dust_temperature = get_field(fc, "MgSiO3_dust_temperature")
    my_fields.Fe3O4_dust_temperature = get_field(fc, "Fe3O4_dust_temperature")
    my_fields.AC_dust_temperature = get_field(fc, "AC_dust_temperature")
    my_fields.SiO2_dust_temperature = get_field(fc, "SiO2_dust_temperature")
    my_fields.MgO_dust_temperature = get_field(fc, "MgO_dust_temperature")
    my_fields.FeS_dust_temperature = get_field(fc, "FeS_dust_temperature")
    my_fields.Al2O3_dust_temperature = get_field(fc, "Al2O3_dust_temperature")
    my_fields.ref_org_dust_temperature = get_field(fc, "ref_org_dust_temperature")
    my_fields.vol_org_dust_temperature = get_field(fc, "vol_org_dust_temperature")
    my_fields.H2O_ice_dust_temperature = get_field(fc, "H2O_ice_dust_temperature")

    return my_fields

def solve_chemistry(fc, my_dt):
    cdef double dt_value = <double> my_dt

    cdef chemistry_data chem_data = fc.chemistry_data
    cdef c_chemistry_data my_chemistry = chem_data.data.data
    cdef c_chemistry_data_storage my_rates = chem_data.rates
    cdef c_code_units my_units = chem_data.units

    cdef int buf[7] # used for storage by members of my_fields
    cdef c_field_data my_fields = setup_field_data(fc, buf, False)

    cdef int ret = c_local_solve_chemistry(
        &my_chemistry,
        &my_rates,
        &my_units,
        &my_fields,
        my_dt)

    if (ret == GRACKLE_FAIL_VALUE):
        raise RuntimeError(f"Error occured within local_solve_chemistry")

ctypedef int (*calc_prop_fn)(c_chemistry_data*, c_chemistry_data_storage*,
			     c_code_units*, c_field_data*, gr_float*)

cdef void _calculate_helper(object fc, object field_name, object func_name,
                            calc_prop_fn func) except *:
    # handle all of the setup before calling the function:
    cdef chemistry_data chem_data = fc.chemistry_data
    cdef c_chemistry_data my_chemistry = chem_data.data.data
    cdef c_chemistry_data_storage my_rates = chem_data.rates
    cdef c_code_units my_units = chem_data.units

    cdef int buf[7] # used for storage by members of my_fields
    cdef c_field_data my_fields = setup_field_data(fc, buf, True)
    cdef gr_float * output_field = get_field(fc, field_name)

    # now actually call the function
    cdef int ret = func(&my_chemistry, &my_rates, &my_units, &my_fields,
                        output_field)
    if (ret == GRACKLE_FAIL_VALUE):
        raise RuntimeError(f"Error occured within {func_name}")
    
def calculate_cooling_time(fc):
    _calculate_helper(fc, "cooling_time", "local_calculate_cooling_time",
                      &c_local_calculate_cooling_time)

def calculate_gamma(fc):
    _calculate_helper(fc, "gamma", "local_calculate_gamma",
                      &c_local_calculate_gamma)

def calculate_pressure(fc):
    _calculate_helper(fc, "pressure", "local_calculate_pressure",
                      &c_local_calculate_pressure)

def calculate_temperature(fc):
    _calculate_helper(fc, "temperature", "local_calculate_temperature",
                      &c_local_calculate_temperature)

def calculate_dust_temperature(fc):
    _calculate_helper(fc, "dust_temperature",
                      "local_calculate_dust_temperature",
                      &c_local_calculate_dust_temperature)

def get_grackle_version():
    cdef c_grackle_version version_struct = c_get_grackle_version()
    # all members of version_struct are string literals (i.e. don't call free)
    return {"version" : version_struct.version.decode('UTF-8'),
            "branch" : version_struct.branch.decode('UTF-8'),
            "revision" : version_struct.revision.decode('UTF-8')}

cdef list _get_parameter_name_list(const char*(*get_param)(unsigned int)):
    # the arg should be param_name_int, param_name_double, or param_name_string

    cdef list out = []
    cdef const char* tmp
    cdef unsigned int i = 0
    while True:
        tmp = get_param(i)
        if tmp is NULL:
            return out
        else:
            out.append(tmp.decode('UTF-8'))
            i+=1

_NOSETVAL = object() # <- acts as a dummy argument

cdef class _wrapped_c_chemistry_data:

    cdef c_chemistry_data data
    cdef dict _string_buffers
    # Each field in data that holds a string value, may have a corresponding
    # entry in _string_buffers (the key matches the name of the field).
    #
    # - if _string_buffers DOESN'T have an entry for <field>, then data.<field>
    #   must currently store a default value. Depending on the specifics of
    #   <field>, data.<field> holds either a NULL pointer or a pointer to a
    #   string literal (stored in the C library).
    #
    # - if _string_buffers DOES have an entry for <field>, then data.<field>
    #   points to the buffer of the Python bytes object given by
    #   _string_buffers["<field>"]. In CPython, the string is always terminated
    #   by a null character (the Python interface just hides if from users)

    def __cinit__(self):
        local_initialize_chemistry_parameters(&self.data)
        self._string_buffers = {}

    def _access_struct_field(self, key, val = None):
        """
        Return a copy of the value of the field stored in the wrapped struct.

        When val is not None, this function updates the stored value first (the
        returned value is effectively a copy of val after some type coercion)
        """
        cdef c_chemistry_data* data_ptr = &self.data

        # determine whether the field needs to be updated
        update_field = (val is not _NOSETVAL)

        # coerce key to a bytes object and then get the analogous null
        # terminated string to pass to the C functions
        coerced_key = key.encode('ascii') if isinstance(key, str) else key
        cdef char* _key = coerced_key # _key's lifetime is tied to coerced_key

        # handle the case where key is an integer
        cdef int* int_p = local_chemistry_data_access_int(data_ptr, _key)
        if int_p is not NULL:
            if update_field:
                coerced_val = int(<int?>val)
                if coerced_val != val: # prevent invalid assignment of a
                                       # non-integer floating point
                    raise TypeError("must be convertable to an int without a "
                                    "loss of information.")
                int_p[0] = <int>coerced_val
            return int(int_p[0])

        # handle the case where key is a double
        cdef double* dbl_p = local_chemistry_data_access_double(data_ptr, _key)
        if dbl_p is not NULL:
            if update_field:
                dbl_p[0] = <double?>val # <double?> cast performs type checking
            return float(dbl_p[0])

        # handle the case where key is a string
        cdef char* tmp = NULL
        cdef char** str_p = local_chemistry_data_access_string(data_ptr, _key)
        if (str_p is not NULL): # this case requires additional care

            if update_field:
                # coerce val to a bytes object & store in self._string_buffers
                if isinstance(val, str):
                    self._string_buffers[key] = bytes(val.encode('ascii'))
                elif isinstance(val, (bytes,bytearray)):
                    self._string_buffers[key] = bytes(val)
                else:
                    raise TypeError(type(val))

                assert b'\0' not in self._string_buffers[key] # sanity check
                tmp = <bytes>self._string_buffers[key]
                str_p[0] = tmp

            elif (str_p[0] is NULL):
                # handle the case where we are accessing a default field value
                # and it was initialized to a NULL pointer
                return None

            # for simplicity, just return a new copy of the contained string.
            # (this correctly handles the case where str_p[0] holds a pointer
            # to a string literal managed by the c library)
            return bytes(str_p[0])

        raise KeyError(key) # the key is not recognized

    def __getitem__(self, key):
        return self._access_struct_field(key, val = _NOSETVAL)

    def __setitem__(self, key, value):
        self._access_struct_field(key, val = value)

    @staticmethod
    def int_keys(): return _get_parameter_name_list(param_name_int)

    @staticmethod
    def double_keys(): return _get_parameter_name_list(param_name_double)

    @staticmethod
    def string_keys(): return _get_parameter_name_list(param_name_string)

    def __iter__(self):
        return iter(self.int_keys() + self.double_keys() + self.string_keys())

    def __len__(self):
        return (len(self.int_keys()) + len(self.double_keys()) +
                len(self.string_keys()))

    def __deepcopy__(self, memo):
        """
        Custom deepcopy implementation. The memo dictionary is an opaque object
        """

        cdef _wrapped_c_chemistry_data out = _wrapped_c_chemistry_data()

        # the following implementation would be faster and should work, but I
        # have concerns that it could be broken easily:
        #    out.data = self.data
        #    for k in self.string_keys():
        #        out[k] = self[k]
        #    return out
        #
        # Our actual implementation is much more robust (harder to break):
        for k in self:
            out[k] = self[k]
        return out

cdef list _query_field_names(
    c_chemistry_data_storage* rates, int64_t category, object field_name_descr
) except *:
    """get list of field names in the specified category for current configuration
    """

    # get number of fields
    cdef int64_t n
    cdef int ret = gr_get_field_id(rates, category, NULL, &n)
    if ret != GR_SUCCESS:
        raise RuntimeError(f"unable to query number {field_name_descr}")

    out = []
    cdef char* str_tmp = NULL
    for i in range(n):
        ret = gr_get_field_name(rates, category, i, &str_tmp)
        if ret != GR_SUCCESS:
            raise RuntimeError(f"{field_name_descr} query failed for {i=}")
        out.append(str_tmp.decode('UTF-8'))
    return out


def _portable_reshape(arr: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    """
    Reshape a numpy array (raises an error if a copy can't be avoided)
    """
    if np.__version__.startswith("1.") or np.__version__.startswith("2.0."):
        out = arr.view()
        out.shape = shape
        return out
    else:
        return arr.reshape(shape, order="C", copy=False)


class RatequeryFailException(Exception):
    pass

cdef int64_t rateq_raw_nonshape_prop(
    c_chemistry_data_storage *ptr,
    grunstable_rateid_type rate_id,
    grunstable_ratequery_prop_kind prop_kind,
) except*:
    """
    queries a non-shape property & raises RatequeryFailException on failure

    This **ONLY** exists to simplify the implementation of rateq_get_prop
    """
    cdef int64_t buf
    cdef int ret = grunstable_ratequery_prop(ptr, rate_id, prop_kind, &buf)
    if ret != GR_SUCCESS:
        raise RatequeryFailException()
    return buf

cdef object rateq_get_prop(
    c_chemistry_data_storage *ptr,
    grunstable_rateid_type rate_id,
    grunstable_ratequery_prop_kind prop_kind,
) except*:
    """
    query the property and coerce the result to the appropriate python type

    Notes
    -----
    If performance becomes a concern, we should stop using
    RatequeryFailException.
    """
    cdef int64_t buf[7]
    cdef int ret_code
    if prop_kind == GRUNSTABLE_QPROP_SHAPE:
        ndim = rateq_get_prop(ptr, rate_id, prop_kind=GRUNSTABLE_QPROP_NDIM)
        if ndim > 7:
            raise RuntimeError(
                f"rate_id {rate_id} has a questionable number of dims: {ndim}"
            )
        elif ndim == 0:
            return ()
        else:
            ret_code = grunstable_ratequery_prop(
                ptr, rate_id, GRUNSTABLE_QPROP_SHAPE, &buf[0]
            )
            if ret_code != GR_SUCCESS:
                raise RuntimeError(
                    f"shape query fail after ndim query success, for {rate_id=}"
                )
            return tuple(int(buf[i]) for i in range(ndim))
    elif (prop_kind == GRUNSTABLE_QPROP_NDIM or
          prop_kind == GRUNSTABLE_QPROP_MAXITEMSIZE):
        buf[0] = rateq_raw_nonshape_prop(ptr, rate_id, prop_kind)
        return int(buf[0])
    elif prop_kind == GRUNSTABLE_QPROP_WRITABLE:
        buf[0] = rateq_raw_nonshape_prop(ptr, rate_id, prop_kind)
        return bool(buf[0])
    elif prop_kind == GRUNSTABLE_QPROP_DTYPE:
        buf[0] = rateq_raw_nonshape_prop(ptr, rate_id, prop_kind)
        if buf[0] == GRUNSTABLE_TYPE_F64:
            return float
        elif buf[0] == GRUNSTABLE_TYPE_STR:
            return str
        else:
            # did we forget to update this function after adding a dtype?
            raise RuntimeError(f"{rate_id=} has an unknown dtype")
    else:
        # did we forget to update this function after adding a new prop_kind?
        raise ValueError(f"recieved an unknown prop_kind: {prop_kind}")

cdef list rateq_load_string(
    c_chemistry_data_storage *ptr,
    grunstable_rateid_type rate_id,
    Py_ssize_t n_items,
    object key
):
    """
    Load the single string or list of strings associated with rate_id

    Notes
    -----
    strings are very much a special case (compared to say floating point
    values or integer values)
    """
    # reminder: when Cython casts python's built-in (arbitrary precision) int type to a
    #     C type will check for overflows during the cast
    #     https://cython.readthedocs.io/en/3.0.x/src/quickstart/cythonize.html

    # query max number of bytes per string (includes space for trailing '\0')
    cdef Py_ssize_t bytes_per_string
    try:
        bytes_per_string= <Py_ssize_t>(
            rateq_get_prop(ptr, rate_id, GRUNSTABLE_QPROP_MAXITEMSIZE)
        )
    except OverflowError:
        raise RuntimeError(f"bytes per string is suspiciously big ({key=})") from None

    # let's confirm that the allocation size doesn't exceed the max value of Py_ssize_t
    # -> technically, the max allocation size shouldn't exceed SIZE_MAX from C's
    #    <stdint.h> header (i.e. the max value of size_t)
    # -> for simplicity, we require that it doesn't exceed the max value of Py_ssize_t
    #    (by definition, the max value represented by Py_ssize_t uses 1 less bit of
    #    storage than SIZE_MAX)
    cdef Py_ssize_t max_alloc_size = sys.maxsize  # sys.maxsize is max val of Py_ssize_t
    if (max_alloc_size / bytes_per_string) < n_items:
        raise RuntimeError(f"{key=} requires too much memory to load")

    # allocate memory
    cdef char* str_storage = <char*> malloc(bytes_per_string * n_items)
    cdef char** str_array = <char* const*> malloc(sizeof(char*) * n_items)
    cdef Py_ssize_t i
    cdef list out = []
    try:
        for i in range(n_items):
            str_array[i] = &str_storage[i*bytes_per_string]

        if (grunstable_ratequery_get_str(ptr, rate_id, <char* const *>str_array)
            != GR_SUCCESS):
            raise RuntimeError(f"Error retrieving data for the \"{key}\" key")

        for i in range(n_items):
            out.append((<bytes>str_array[i]).decode("ASCII"))
    finally:
        free(str_array)
        free(str_storage)

    return out


cdef object rateq_load_f64(
    c_chemistry_data_storage *ptr,
    grunstable_rateid_type rate_id,
    Py_ssize_t n_items,
    object key
):
    """
    Returns a 1D numpy array of loaded 64-bit floats

    Notes
    -----
    If we add more types (other than strings), it would be easier to use cython's
    fused-type functionality to generalize this function
    """
    out = np.empty(shape=(n_items,), dtype=np.float64)
    cdef double[:] memview = out
    if grunstable_ratequery_get_f64(ptr, rate_id, &memview[0]) != GR_SUCCESS:
        raise RuntimeError(f"Error retrieving data for the \"{key}\" key")

    # we set the WRITABLE flag to False so that people don't mistakenly believe
    # that by modifying the array in place that they are updating Grackle's
    # internal buffers
    out.setflags(write=False)
    return out


cdef class _rate_mapping_access:
    # This class is used internally by the chemistry_data extension class to
    # wrap its chemistry_data_storage ptr and provide access to the stored
    # rates (that are registered with the string lookup API functions)
    #
    # - chemistry_data_storage is responsible for making sure that instances of
    #   this object are destroyed and overwritten as necessary (otherwise, this
    #   could try to access garbage data)
    # - we support a case where the ptr is NULL to ensure that chemistry_data
    #   extension type has sensible behavior when the chemistry_data_storage
    #   is uninitialized (if we wanted this to exist as a standalone object,
    #   we might make some different choices)

    cdef c_chemistry_data_storage *_ptr
    cdef dict _cached_name_rateid_map

    # holds an object returned by weakref.ref that was called on the object
    # that owns the wrapped _ptr.
    # -> this is tracked purely as a safety mechanism to ensure that we won't
    #    try to access a dangling pointer (to guard against programming mistakes
    #    within the python module)
    # -> if we are extremely concerned about performance, we can probably remove
    #    this attribute
    cdef object _parent_weakref

    def __cinit__(self):
        self._ptr = NULL
        self._cached_name_rateid_map = None

    def __init__(self):
        # Prevent accidental instantiation from normal Python code
        raise TypeError("This class cannot be instantiated directly.")

    @staticmethod
    cdef _rate_mapping_access from_ptr(c_chemistry_data_storage *ptr,
                                       object parent_weakref):
        """
        Construct a _rate_mapping_access instance from the provided pointer
        """
        cdef _rate_mapping_access out = _rate_mapping_access.__new__(
            _rate_mapping_access
        )
        out._ptr = ptr
        out._parent_weakref = parent_weakref
        return out

    @property
    def _name_rateid_map(self):
        """returns a mapping between rate names and rate id"""

        parent_weakref = self._parent_weakref
        if parent_weakref() is None:
            raise RuntimeError(
                "this appears to be a dangling instance. Access to rates "
                "can't be provided when the parent has been garbage collected"
            )
        elif self._cached_name_rateid_map is not None:
            return self._cached_name_rateid_map
        elif self._ptr is NULL:
            raise RuntimeError(
                "this instance hasn't been configured with a pointer for it "
                "access retrieve data from"
            )

        cdef dict out = {}
        cdef const char* rate_name
        cdef grunstable_rateid_type rate_id
        cdef unsigned long long i = 0
        while True:
            rate_name = grunstable_ith_rate(self._ptr, i, &rate_id)
            if rate_name is NULL:
                self._cached_name_rateid_map = out
                return out
            out[rate_name.decode('UTF-8')] = int(rate_id)
            i+=1

    def _try_get_shape_type_pair(
        self, rate_id: int
    ) -> tuple[tuple[int, ...], type[float] | type[str]]:
        """
        try to query the shape associated with rate_id
        """
        cdef grunstable_rateid_type casted_id = <grunstable_rateid_type>(rate_id)
        try:
            shape = rateq_get_prop(self._ptr, casted_id, GRUNSTABLE_QPROP_SHAPE)
            dtype = rateq_get_prop(self._ptr, casted_id, GRUNSTABLE_QPROP_DTYPE)
            return (shape, dtype)
        except RatequeryFailException:
            return None

    def _get_rate(self, key: str):
        """
        Returns a numpy array that holds a copy of grackle's internal data
        associated with `key`

        Parameters
        ----------
        key: str
            The name of the quantity to access

        Returns
        -------
        np.ndarray or float or list of strings or string
            The retrieved value
        """

        # lookup the rate_id and shape of the rates
        rate_id = self._name_rateid_map[key]
        shape, dtype = self._try_get_shape_type_pair(rate_id)

        ndim = len(shape)
        nelements = 1 if shape == () else np.prod(shape)

        if dtype == str:
            if ndim > 1:
                raise RuntimeError("multi-dimensional arrays of strings aren't alowed")
            out = rateq_load_string(self._ptr, rate_id, nelements, key)
        elif dtype == float:
            out = rateq_load_f64(self._ptr, rate_id, nelements, key)
        else:
            raise RuntimeError(f"no support (yet?) for rates of {dtype} values")

        # declare a few memoryview types
        if shape == ():
            return dtype(out[0])
        elif ndim != 1:
            return _portable_reshape(out, shape=shape)
        return out

    def _set_rate(self, key, val):
        """
        Copies value(s) into the Grackle solver's internal buffer associated
        with `key`

        Parameters
        ----------
        key: str
            The name of the quantity to modify
        val: array_like
            The values to be written
        """
        # lookup the rate_id and shape of the rates
        rate_id = self._name_rateid_map[key]
        shape, dtype = self._try_get_shape_type_pair(rate_id)

        if dtype == str:
            raise ValueError(
                f"Grackle doesn't support assignment to keys (like \"{key}\") that are"
                "associated with string values"
            )
        elif dtype != float:
            raise RuntimeError(f"no support (yet?) for rates of {dtype} values")

        # validate that val meets expectations and then coerce to `buf` a 1D numpy
        # array that we can feed to the C function
        if np.shape(val) != shape:
            if shape == ():
                raise ValueError(f"The \"{key}\" key expects a scalar")
            raise ValueError(f"The \"{key}\" expects a value with shape, {shape}")
        elif shape == ():
            coerced = float(val)
            buf = np.array([coerced])
        else:
            coerced = np.asanyarray(val, dtype=np.float64, order="C")
            if hasattr(coerced, "unit") or hasattr(coerced, "units"):
                # val is probably an astropy.Quantity or unyt.unyt_array instance
                raise ValueError(
                    f"'{type(self).__name__}' can't handle numpy.ndarray subclasses "
                    "that attach unit information"
                )
            buf = _portable_reshape(coerced, shape = (coerced.size,))

        # create a memoryview of out (so we can access the underlying pointer)
        cdef const double[:] memview = buf

        if grunstable_ratequery_set_f64(self._ptr, rate_id, &memview[0]) != GR_SUCCESS:
            writable = rateq_get_prop(self._ptr, rate_id, GRUNSTABLE_QPROP_WRITABLE)
            if writable:
                raise RuntimeError(
                    f"Error writing to data associated with the \"{key}\" key"
                )
            else:
                raise ValueError(
                    f"the values associated with the \"{key}\" key can't be overwritten"
                )

    def get(self, key, default=None, /):
        """
        Retrieve the value associated with key, if key is known. Otherwise,
        return the default.
        """
        try:
            return self._get_rate(key)
        except KeyError:
            return default

    def __getitem__(self, key): return self._get_rate(key)

    def __setitem__(self, key, value): self._set_rate(key, value)

    def __iter__(self): return iter(self._name_rateid_map)

    def __len__(self): return len(self._name_rateid_map)


def _get_inj_path_yield_map(
    rate_map: _rate_mapping_access, key_prefix: str
) -> MappingProxyType[str, np.ndarray]:
    """
    A helper function to return read-only mappings of arrays that share a
    common prefix
    """
    if not key_prefix:
        raise ValueError("key_prefix must be a non-empty string")
    # we will strip off the common prefix
    suffix_start = len(key_prefix)

    tmp = {key[suffix_start:] : rate_map[key] for key in rate_map
           if key.startswith(key_prefix)}

    # we return a MappingProxyType rather than a regular dict to reflect the fact
    # users can't directly the mutate the queried entries (the entries also don't
    # have the numpy array's writable flag set to False)
    return MappingProxyType(tmp)

def _get_nuclide_symbol_map(
        rate_map: _rate_mapping_access, key_suffix: str, val_coerce_fn: Any = float
) -> MappingProxyType[str, Any]:
    """
    A helper function to return read-only nuclide property mappings
    """
    if not key_suffix:
        raise ValueError("key_suffix must be a non-empty string")
    keys = rate_map["nuclide.symbols"]
    values = rate_map[f"nuclide.{key_suffix}"]

    # coerce each element in values from scalar numpy datatypes to a python type
    coerced_values_itr = (val_coerce_fn(v) for v in values)

    tmp = dict(zip(keys, coerced_values_itr))
    # we return a MappingProxyType rather than a regular dict to reflect the fact
    # users can't directly the mutate the queried entries
    return MappingProxyType(tmp)


def _query_units(chemistry_data chem_data, object name,
                 object current_a_value):
    """
    Computes the units required by grackle for a given scale-factor value.

    Notes
    -----
    Currently, this mostly exists for testing purposes
    """
    cdef c_chemistry_data_storage* rates = &chem_data.rates

    cdef bytes name_copy
    if isinstance(name, str):
        name_copy = name.encode('ASCII')
    else:
        name_copy = name
    cdef char* units_name = name_copy

    cdef double casted_current_a_value = GR_SPECIFY_INITIAL_A_VALUE

    if current_a_value is not None:
        casted_current_a_value = current_a_value

    return gr_query_units(rates, units_name, casted_current_a_value)
