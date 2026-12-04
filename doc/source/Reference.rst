.. _reference:

API Reference
=============

Grackle has two versions of most functions.

1. The :ref:`primary_functions`, discussed in :ref:`functions`, make
   use of internally stored instances of the :c:data:`chemistry_data`
   and :c:data:`chemistry_data_storage` structs declared in **grackle.h**.

2. :ref:`local_functions` require pointers to :c:data:`chemistry_data`
   and :c:data:`chemistry_data_storage` instances to be provided as
   arguments. These are explicity thread-safe as they use no global data.

Additionally, there are also some :ref:`misc_functions` and :ref:`rate-functions`.

.. _primary_functions:

Primary Functions
-----------------

.. c:function:: int set_default_chemistry_parameters(chemistry_data *my_grackle_data);

   Initializes the ``grackle_data`` data structure. This must be called
   before run-time parameters can be set.

   :param chemistry_data* my_grackle_data: run-time parameters
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int initialize_chemistry_data(code_units *my_units);

   Loads all chemistry and cooling data, given the set run-time parameters.
   This can only be called after :c:func:`set_default_chemistry_parameters`.

   :param code_units* my_units: code units conversions
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int free_chemistry_data ();

   Deallocates all data allocations made during the call to :c:func:`initialize_chemistry_data`.
   Issues may arise if the global ``grackle_data`` data structure was mutated between the call to :c:func:`initialize_chemistry_data` and the call to this function.

   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: void set_velocity_units(code_units *my_units);

   Sets the :c:data:`velocity_units` value of the input ``my_units``
   :c:data:`code_units` struct. For proper coordinates, velocity units are equal
   to :c:data:`length_units` / :c:data:`time_units`. For comoving coordinates,
   velocity units are equal to (:c:data:`length_units` / :c:data:`a_value`) /
   :c:data:`time_units`.

   :param code_units* my_units: code units conversions

.. c:function:: double get_velocity_units(const code_units *my_units);

   Returns the appropriate value for velocity units given the values of
   :c:data:`length_units`, :c:data:`a_value`, and :c:data:`time_units`
   in the input ``my_units`` :c:data:`code_units` struct. For proper coordinates,
   velocity units are equal to :c:data:`length_units` / :c:data:`time_units`.
   For comoving coordinates, velocity units are equal to (:c:data:`length_units`
   / :c:data:`a_value`) / :c:data:`time_units`. Note, this function only returns
   a value, but does not set it in the struct. To set the value in the struct, use
   :c:data:`set_velocity_units`.

   :param code_units* my_units: code units conversions
   :rtype: double
   :returns: velocity_units

.. c:function:: double get_temperature_units(const code_units *my_units);

   Returns the factor that includes unit conversions and fundamental constants that must be multiplied by :c:data:`internal_energy` (in units of :c:data:`velocity_units`\ :sup:`2`) to get temperature (in units of K).
   In more detail:

   - the returned value is defined as m\ :sub:`H`\ \*\ :c:data:`velocity_units`\ :sup:`2`\ /\ k\ :sub:`b`, where m\ :sub:`H` is the Hydrogen mass and k\ :sub:`b` is the Boltzmann constant.

   - under the standard assumption of an ideal gas, temperature is given by :c:data:`internal_energy`\ \*\ ``temperature_units``\ \*\ :math:`(\gamma - 1)`\ \*\ :math:`\mu`, where :math:`\gamma` is the adiabatic index and :math:`\mu` is the mean molecular weight.

   :param code_units* my_units: code units conversions
   :rtype: double
   :returns: temperature_units

.. c:function:: int solve_chemistry(code_units *my_units, grackle_field_data *my_fields, double dt_value);

   Evolves the species densities and internal energies over a given timestep 
   by solving the chemistry and cooling rate equations.

   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param double dt_value: the integration timestep in code units
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int calculate_cooling_time(code_units *my_units, grackle_field_data *my_fields, gr_float *cooling_time);

   Calculates the instantaneous cooling time.

   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* cooling_time: array which will be filled with the calculated cooling time values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int calculate_gamma(code_units *my_units, grackle_field_data *my_fields, gr_float *my_gamma);

   Calculates the effective adiabatic index. This is only useful with
   :c:data:`primordial_chemistry` >= 2 as the only thing that alters gamma from the single
   value is H\ :sub:`2`.

   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* my_gamma: array which will be filled with the calculated gamma values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int calculate_pressure(code_units *my_units, grackle_field_data *my_fields, gr_float *pressure);

   Calculates the gas pressure.

   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* pressure: array which will be filled with the calculated pressure values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int calculate_temperature(code_units *my_units, grackle_field_data *my_fields, gr_float *temperature);

   Calculates the gas temperature.

   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* temperature: array which will be filled with the calculated temperature values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int calculate_dust_temperature(code_units *my_units, grackle_field_data *my_fields, gr_float *dust_temperature);

   Calculates the dust temperature. The dust temperature calculation is
   modified from its original version (Section 4.3 of `Smith et al. 2017
   <http://ui.adsabs.harvard.edu/abs/2017MNRAS.466.2217S>`__) to also
   include the heating of dust grains by the interstellar radiation field
   following equation B15 of `Krumholz (2014)
   <https://ui.adsabs.harvard.edu/abs/2014MNRAS.437.1662K/abstract>`__.

   Using this function requires :c:data:`dust_chemistry` > 0 and :c:data:`primordial_chemistry` > 1.

   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* dust_temperature: array which will be filled with the calculated dust temperature values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: grackle_version get_grackle_version();

   Constructs and returns a :c:type:`grackle_version` struct that
   encodes the version information for the library.

   :rtype: `grackle_version`

.. _local_functions:

Local Functions
---------------

These can be used to create explicitly thread-safe code or to call
the various functions with different parameter values within a
single code.

.. _local_setup_data-storage:

Initializing/Configuring Chemistry Parameters and Storage
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++

..
   COMMENT BLOCK
   This section helps simplify the description of the local function
   (it provides a place for us to point people to when we talk about
   expectations for how the arguments are initialized). Furthermore,
   there currently isn't any other place where we currently provide
   this sort of overview of using the local functions.

   In reality this content probably fits better on the page about
   "Adding Grackle to Your Simulation Code". However, this duplicates
   a bunch of content related to using the global Primary functions.
   Maybe we could use the sphinx_tabs extension...


The approach for initializing/configuring the :c:data:`chemistry_data` and :c:data:`chemistry_data_storage` structs for use with the :ref:`local_functions` differs to some degree from the :ref:`previously described approach <setup_data-storage>` that is used with :ref:`primary_functions`.

We highlight the steps down below.
For the sake of argument let's imagine that the user is storing the chemistry data in a variable called ``my_chemistry``.

1. First, the user should allocate ``my_chemistry`` and initialize the stored parameters with :c:func:`local_initialize_chemistry_parameters`.

   .. code-block:: c++

      chemistry_data *my_chemistry = new chemistry_data;
      if (local_initialize_chemistry_parameters(my_chemistry) == 0) {
         fprintf(stderr, "Error in local_initialize_chemistry_parameters.\n");
      }

2. Next, the user can configure the stored parameters.
   They can do this by directly modifying the stored parameters (e.g. ``my_chemistry->use_grackle = 1``) or by using the :ref:`dynamic-api`.

After the user has finished initializing ``my_chemistry``, and has configured an instance of :c:data:`code_units` (more detail provided :ref:`here <code-units>`), they can initialize an instance of :c:data:`chemistry_data_storage` with 
:c:func:`local_initialize_chemistry_data`:

.. code-block:: c++

  chemistry_data_storage* my_rates = new chemistry_data_storage;
  if (local_initialize_chemistry_data(my_chemistry, my_rates, &my_units) == 0) {
    fprintf(stderr, "Error in local_initialize_chemistry_data.\n");
    return 0;
  }

Configuration/Cleanup Functions
+++++++++++++++++++++++++++++++

.. c:function:: int local_initialize_chemistry_parameters \
                (chemistry_data *my_chemistry);

   Initializes the parameters stored in the :c:type:`chemistry_data` data structure to their default values.
   This should be called before run-time parameters are set.

   This is the "local" counterpart to :c:func:`set_default_chemistry_parameters`.

   :param chemistry_data \*my_chemistry: run-time parameters
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int local_initialize_chemistry_data \
                (chemistry_data *my_chemistry, \
                chemistry_data_storage *my_rates, \
                code_units *my_units);

   Allocates storage for and initializes the values of all relevant chemistry and cooling rate data.
   This data is stored within the provided :c:data:`chemistry_data_storage` struct.
   This is the "local" counterpart to :c:func:`initialize_chemistry_data`.

   This function should only be called after the user has finished configuring both ``my_chemistry`` and ``my_units``.
   This function assumes that none of ``my_rates``'s members of pointer type hold valid memory addresses (i.e. where applicable, the function allocates fresh storage and makes no attempts to deallocate/reuse storage).

   After calling this function, the user should avoid modifying any of the fields of ``my_chemistry``.
   The user should also be careful to only modify values in ``my_units`` in a way that satisfies the criteria discussed in :ref:`comoving_coordinates` (this discussion also applies to proper coordinates).

   To deallocate any storage allocated by this function, use :c:func:`free_chemistry_data`.

   :param chemistry_data \*my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage \*my_rates: chemistry and cooling rate data structure
   :param code_units \*my_units: code units conversions
   :rtype: int
   :returns: 1 (success) or 0 (failure)

   .. note::
      In addition to modifying the contents of ``my_rates``, this function may also mutate the values stored in ``my_chemistry`` to set them to "more sensible" values (based on other values stored in ``my_chemistry``).


.. c:function:: int local_free_chemistry_data \
                (chemistry_data *my_chemistry, \
                chemistry_data_storage *my_rates);

   Deallocates all data held by the members of ``my_rates`` allocated during its initialization in :c:func:`local_initialize_chemistry_data` (or :c:func:`initialize_chemistry_data`).
   Issues may arise if ``my_chemistry`` was mutated between the initialization of ``my_rates`` and the call to this function.

   This is the "local" counterpart to :c:func:`free_chemistry_data`.

   :param chemistry_data \*my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage \*my_rates: previously initialized chemistry and cooling rate data structure
   :rtype: int
   :returns: 1 (success) or 0 (failure)
   

Chemistry Functions
+++++++++++++++++++

.. c:function:: int local_solve_chemistry(chemistry_data *my_chemistry, chemistry_data_storage *my_rates, code_units *my_units, grackle_field_data *my_fields, double dt_value);

   Evolves the species densities and internal energies over a given timestep
   by solving the chemistry and cooling rate equations.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage* my_rates: chemistry and cooling rate data structure
   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param double dt_value: the integration timestep in code units
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int local_calculate_cooling_time(chemistry_data *my_chemistry, chemistry_data_storage *my_rates, code_units *my_units, grackle_field_data *my_fields, gr_float *cooling_time);

   Calculates the instantaneous cooling time.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage* my_rates: chemistry and cooling rate data structure
   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* cooling_time: array which will be filled with the calculated cooling time values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int local_calculate_gamma(chemistry_data *my_chemistry, chemistry_data_storage *my_rates, code_units *my_units, grackle_field_data *my_fields, gr_float *my_gamma);

   Calculates the effective adiabatic index. This is only useful with
   :c:data:`primordial_chemistry` >= 2 as the only thing that alters gamma from the single
   value is H\ :sub:`2`.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage* my_rates: chemistry and cooling rate data structure
   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* my_gamma: array which will be filled with the calculated gamma values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int local_calculate_pressure(chemistry_data *my_chemistry, chemistry_data_storage *my_rates, code_units *my_units, grackle_field_data *my_fields, gr_float *pressure);

   Calculates the gas pressure.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage* my_rates: chemistry and cooling rate data structure
   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* pressure: array which will be filled with the calculated pressure values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int local_calculate_temperature(chemistry_data *my_chemistry, chemistry_data_storage *my_rates, code_units *my_units, grackle_field_data *my_fields, gr_float *temperature);

   Calculates the gas temperature.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage* my_rates: chemistry and cooling rate data structure
   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* temperature: array which will be filled with the calculated temperature values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. c:function:: int local_calculate_dust_temperature(chemistry_data *my_chemistry, chemistry_data_storage *my_rates, code_units *my_units, grackle_field_data *my_fields, gr_float *dust_temperature);

   Calculates the dust temperature.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param chemistry_data_storage* my_rates: chemistry and cooling rate data structure
   :param code_units* my_units: code units conversions
   :param grackle_field_data* my_fields: field data storage
   :param gr_float* dust_temperature: array which will be filled with the calculated dust temperature values
   :rtype: int
   :returns: 1 (success) or 0 (failure)

.. _dynamic_api_functions:

Dynamic Configuration Functions
+++++++++++++++++++++++++++++++

.. c:function:: unsigned int grackle_num_params(const char* type_name)

   Returns the number of parameters of a given type that are stored as members of the :c:data:`chemistry_data` struct.
   The argument is expected to be ``"int"``, ``"double"``, or ``"string"``.
   This will return ``0`` for any other argument

The following functions are used to provide dynamic access to members of the :c:data:`chemistry_data` struct. They will return ``NULL`` when ``my_chemistry`` is ``NULL``, ``param_name`` isn't a known parameter, or the ``param_name`` is not associated with the type mentioned in the function name.

.. c:function:: int* local_chemistry_data_access_int(chemistry_data *my_chemistry, const char* param_name);

   Returns the pointer to the member of ``my_chemistry`` associated with ``param_name``.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param const char* param_name: the name of the parameter to access.
   :rtype: int*

.. c:function:: double* local_chemistry_data_access_double(chemistry_data *my_chemistry, const char* param_name);

   Returns the pointer to the member of ``my_chemistry`` associated with ``param_name``.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param const char* param_name: the name of the parameter to access.
   :rtype: double*

.. c:function:: char** local_chemistry_data_access_string(chemistry_data *my_chemistry, const char* param_name);

   Returns the pointer to the member of ``my_chemistry`` associated with ``param_name``.

   :param chemistry_data* my_chemistry: :ref:`fully configured <local_setup_data-storage>` run-time parameters
   :param const char* param_name: the name of the parameter to access.
   :rtype: char**

The following functions are used to query the name of the ith field of the :c:data:`chemistry_data` struct of a particular type.

.. c:function:: const char* param_name_int(unsigned int i);

   Query the name of the ith ``int`` field from :c:data:`chemistry_data`.

   .. warning:: The order of parameters may change between different versions of Grackle.

   :param unsigned int i: The index of the accessed parameter
   :rtype: const char*
   :returns: Pointer to the string-literal specifying the name. This is ``NULL``, if :c:data:`chemistry_data` has ``i`` or fewer ``int`` members
   
.. c:function:: const char* param_name_double(unsigned int i);

   Query the name of the ith ``double`` field from :c:data:`chemistry_data`.

   .. warning:: The order of parameters may change between different versions of Grackle.

   :param unsigned int i: The index of the accessed parameter
   :rtype: const char*
   :returns: Pointer to the string-literal specifying the name. This is ``NULL``, if :c:data:`chemistry_data` has ``i`` or fewer ``double`` members.

.. c:function:: const char* param_name_string(unsigned int i);

   Query the name of the ith ``string`` field from :c:data:`chemistry_data`.

   .. warning:: The order of parameters may change between different versions of Grackle.

   :param unsigned int i: The index of the accessed parameter
   :rtype: const char*
   :returns: Pointer to the string-literal specifying the name. This is ``NULL``, if :c:data:`chemistry_data` has ``i`` or fewer ``string`` members.

.. _misc_functions:

Miscellaneous Functions
-----------------------

.. c:function:: int gr_initialize_field_data(grackle_field_data *my_fields);

   Initializes the struct-members stored in the :c:type:`grackle_field_data` data structure to their default values.

   This function must assume that any existing data within the data structure is garbage data.
   In other words, when this function goes to overwrite a given member of :c:type:`grackle_field_data`, it completely ignores the value currently held by the member (i.e. the function does not provide special handling for members holding non- ``NULL`` pointers).
   Consequently, this function should **ONLY** be called **BEFORE** initializing any members of the data structure (if it's called at any other time, the program may leak memory resources).

   :param grackle_field_data \*my_fields: uninitialized field data storage
   :rtype: int
   :returns: 1 (success) or 0 (failure)


.. c:function:: double gr_query_units(const chemistry_data_storage * my_rates, const char* units_name, double current_a_value);

   .. versionadded:: 3.4
   
   Queries the expected value of a unit quantity at an arbitrary cosmological scale factor.

   In more detail, makes strong assumptions about the contents of the :c:type:`code_units` data structure based on its initial configuration when initializing :c:type:`chemistry_data_storage` (in :c:func:`initialize_chemistry_data` or :c:func:`local_initialize_chemistry_data`).
   The :c:type:`code_units`'s contents cannot change in simulations without comoving coordinates. 
   In simulations with comoving coordinates, grackle's functions expect the caller to change the :c:type:`code_units`'s configuration in a manner that is parameterized by the data structure's initial configuration and the current cosmologial scale factor.

   This function primarily exists as a convenience tool for downstream developers to query what the data structure's contents should be at a given cosmological scale factor.

   :type my_rates: const chemistry_data_storage \* 
   :param my_rates: fully initialized chemistry and cooling rate data structure
   :type units_name: const char \*
   :param units_name: The name of the unit quantity to be queried. Allowed options include ``"a_value"``, ``"a_units``", ``"density_units"``, ``"length_units"``, ``"temperature_units"``, ``"time_units"``, ``"velocity_units"``.
   :type current_a_value: double
   :param current_a_value: The current value of the expansion factor in units of :c:data:`a_units`. When passed a value given by the ``GR_SPECIFY_INITIAL_A_VALUE`` constant, the function assumes that you want the value used during initial configuration.
   :rtype: double
   :returns: Value associated with the quantity. A negative value denotes an error.

   .. note::

      The ``GR_SPECIFY_INITIAL_A_VALUE`` constant will always be defined in the same scope as this function.
      Be aware, we may allow the associated value to change over time.

   .. warning::

      If grackle was configured with ``comoving_coordinates == 0``, this function considers any choice of ``current_a_value`` other than ``GR_SPECIFY_INITIAL_A_VALUE`` or an **EXACT** match to the initial choice of ``a_value`` to be an error.

.. c:function:: int gr_check_consistency();

   .. versionadded:: 3.4

   Verifies the consistency between the Grackle libraries used at compile time and runtime.

   At the time of writing, the function simply verifies that the definitions of :c:type:`gr_float` are consistent.
   In the future, this function may perform other checks (e.g. version consistency).
   
   The most common cause for this function to fail is that an application was compiled with headers from one Grackle installation, and is dynamically linked against a shared library from a separate incompatible Grackle installation.

   :rtype: int
   :returns: ``GR_SUCCESS`` if successful


.. _category_constants:

Here we defined some integer-value constants that are to describe categories of fields.
Users should refrain from assuming they are compile-time constants (i.e. there's a
chance we could convert them to global variables in the future).

.. warning:: The precise values of these constants may change between different versions of Grackle.

.. c:macro:: GR_FIELD_CAT_INJ_PATHWAY

   This category includes all fields tracked by the :c:data:`inject_pathway_metal_density` member of the :c:type:`grackle_field_data` struct.

   .. versionadded:: 3.5

.. c:macro:: GR_FIELD_CAT_EXT_RAD_RXNRATE

   This category includes all fields tracked by the :c:data:`radiative_rxn_rates` member of the :c:type:`grackle_field_data` struct.

   .. versionadded:: 3.5

The preceeding constant(s) are used by the following functions.


.. c:function:: int gr_get_field_id(const chemistry_data_storage* my_rates, int64_t category, const char* name, int64_t* out);

   queries the id associated with the specifed field name.
   An id of ``-1`` indicates that the supplied name is **NOT** part of the supplied field category (a function call that leads to this outcome will report that it succeeded)

   When the ``name`` argument is passed a ``NULL`` pointer, the function queries the number of fields associated with the specified category.

   :param my_rates: encodes current grackle configuration
   :param category: a :ref:`constant <category_constants>` denoting the relevant category
   :param name: the queried field name
   :param out: pointer where the result will be stored
   :returns: ``GR_SUCCESS`` if successful.
             (The case where a field called ``name`` isn't tracked is still considered a success.

   .. versionadded:: 3.5


.. c:function:: int gr_get_field_name(const chemistry_data_storage* my_rates, int64_t category, int64_t id, const char** out);

   Queries the field name associated with the specified ``id``.
   The lifetime of the retrieved string is tied to the lifetime of the ``my_rates`` argument.

   .. warning::

      Unspecified behavior occurs if ``id`` doesn't satisfy :c:expr:`0 <= id && id < hi`.
      ``hi`` can be found by calling :c:expr:`gr_get_field_id(my_rates, category, NULL, &hi)`.
      If ``hi`` is ``0``, then any ``id`` value produces unspecified behavior.

   :param my_rates: encodes current grackle configuration
   :param category: a :ref:`constant <category_constants>` denoting the relevant category
   :param id: the index to check
   :param out: pointer where the result will be stored
   :returns: ``GR_SUCCESS`` if successful

   .. versionadded:: 3.5

.. c:function:: int gr_global_get_field_id(int64_t category, const char* name, int64_t* out);

   Counterpart of :c:func:`gr_get_field_id` that queries the id associated with the specifed field name for a grackle configuration tracked in global variables (that was configured by the :ref:`primary_functions`).

   See :c:func:`gr_get_field_id` for more details about how to use this function.

   .. warning::

      This function triggers undefined behavior if a valid global grackle configuration isn't currently being tracked (reminder a successful call to :c:func:`initialize_chemistry_data` fully initializes a configuration and a call to :c:func:`free_chemistry_data` cleans up the configuration).

   .. note::

      This function primarily exists in order to support the Fortran bindings.

   .. versionadded:: 3.5


.. c:function:: int gr_global_get_field_name(int64_t category, int64_t id, const char** out);

   Counterpart of :c:func:`gr_get_field_name` the field name associated with the specified ``id`` for a grackle configuration tracked in global variables (that was configured by the :ref:`primary_functions`).

   See :c:func:`gr_get_field_name` for more details about how to use this function.

   .. warning::

      This function triggers undefined behavior if a valid global grackle configuration isn't currently being tracked (reminder a successful call to :c:func:`initialize_chemistry_data` fully initializes a configuration and a call to :c:func:`free_chemistry_data` cleans up the configuration).

   .. note::

      This function primarily exists in order to support the Fortran bindings.

   .. versionadded:: 3.5
