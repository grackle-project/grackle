/***********************************************************************
/
/ Initialize chemistry and cooling rate data
/
/
/ Copyright (c) 2013, Enzo/Grackle Development Team.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this
/ software.
************************************************************************/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <time.h>
#include <math.h>
#include "dust/solver.hpp"
#include "grackle.h"
#include "grackle_macros.h"
#include "auto_general.hpp"
#include "chem_model/nuclide_model.hpp"
#include "chem_model/species.hpp"
#include "dust/grain_species_info.hpp"
#include "init_misc_species_cool_rates.hpp"  // free_misc_species_cool_rates
#include "initialize_rates.hpp"
#include "initialize_UVbackground_data.hpp"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "internal_types.hpp" // drop_CollisionalRxnRateCollection
#include "opaque_storage.hpp" // gr_opaque_storage
#include "phys_constants.hpp"
#include "ratequery.hpp"
#include "step_rate_gauss_seidel.hpp"
#include "support/expected.hpp"
#include "support/status_reporting.hpp"
#include "tabulated/initialize_cloudy_data.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

#if (GR_SUCCESS != SUCCESS) || (GR_FAIL != FAIL)
#error "Sanity check failure: GR_SUCCESS must be consistent with SUCCESS and GR_FAIL must be consistent with FAIL"
#endif

static void show_parameters(FILE *fp, chemistry_data *my_chemistry);

static void show_version(FILE *fp)
{
  grackle_version gversion = get_grackle_version();
  fprintf (fp, "\n");
  fprintf (fp, "The Grackle Version %s\n", gversion.version);
  fprintf (fp, "Git Branch   %s\n", gversion.branch);
  fprintf (fp, "Git Revision %s\n", gversion.revision);
  fprintf (fp, "\n");
}


/**
 * Initializes an empty #chemistry_data_storage struct with zeros and NULLs.
 */
static void initialize_empty_chemistry_data_storage_struct(chemistry_data_storage *my_rates)
{

  my_rates->k13dd = NULL;

  my_rates->k24 = 0.;
  my_rates->k25 = 0.;
  my_rates->k26 = 0.;

  my_rates->k27 = 0.;
  my_rates->k28 = 0.;
  my_rates->k29 = 0.;
  my_rates->k30 = 0.;
  my_rates->k31 = 0.;

  my_rates->kphCI_bg = 0.;
  my_rates->kphOI_bg = 0.;
  my_rates->kdissCO_bg = 0.;
  my_rates->kdissOH_bg = 0.;
  my_rates->kdissH2O_bg = 0.;

  my_rates->h2dust = NULL;
  my_rates->h2dustS = NULL;
  my_rates->h2dustC = NULL;

  my_rates->grain_growth_rate = NULL;

  my_rates->n_cr_n = NULL;
  my_rates->n_cr_d1 = NULL;
  my_rates->n_cr_d2 = NULL;

  my_rates->ceHI = NULL;
  my_rates->ceHeI = NULL;
  my_rates->ceHeII = NULL;
  my_rates->ciHI = NULL;
  my_rates->ciHeI = NULL;
  my_rates->ciHeIS = NULL;
  my_rates->ciHeII = NULL;
  my_rates->reHII = NULL;
  my_rates->reHeII1 = NULL;
  my_rates->reHeII2 = NULL;
  my_rates->reHeIII = NULL;
  my_rates->brem = NULL;
  my_rates->comp = 0.;
  my_rates->comp_xray = 0.;
  my_rates->temp_xray = 0.;

  my_rates->piHI = 0.;
  my_rates->piHeI = 0.;
  my_rates->piHeII = 0.;

  my_rates->crsHI = 0.;
  my_rates->crsHeI = 0.;
  my_rates->crsHeII = 0.;

  my_rates->hyd01k = NULL;
  my_rates->h2k01 = NULL;
  my_rates->vibh = NULL;
  my_rates->roth = NULL;
  my_rates->rotl = NULL;
  my_rates->GP99LowDensityLimit = NULL;
  my_rates->GP99HighDensityLimit = NULL;

  my_rates->GAHI = NULL;
  my_rates->GAH2 = NULL;
  my_rates->GAHe = NULL;
  my_rates->GAHp = NULL;
  my_rates->GAel = NULL;

  my_rates->H2LTE = NULL;

  my_rates->HDlte = NULL;
  my_rates->HDlow = NULL;

  my_rates->cieco = NULL;

  my_rates->gammah = 0.;

  my_rates->regr = NULL;

  my_rates->gamma_isrf = 0.;
  my_rates->gamma_isrf2 = 0.;

  my_rates->gas_grain = NULL;
  my_rates->gas_grain2 = NULL;

  my_rates->cieY06 = NULL;

  my_rates->cloudy_data_new = -1;

  my_rates->opaque_storage = NULL;
}

int configure_photo_rate_parameter(chemistry_data *my_chemistry,
                                   const bool par_condition,
                                   int &photo_parameter,
                                   const char *par_name) {
  if (photo_parameter == -1) {
    photo_parameter = 0;
    // only activate parameter if the specified condition is also met
    if (par_condition) {
      if (my_chemistry->UVbackground == 1) {
        photo_parameter += 1;
      }
      if (my_chemistry->use_photo_fields == 1) {
        photo_parameter += 2;
      }
    }
    if (grackle_verbose) {
      fprintf(stdout, "Setting %s to %d.\n", par_name, photo_parameter);
    }
  }

  else {
    if (photo_parameter > 0 && !par_condition) {
      fprintf(stderr, "ERROR: other settings require %s to be set to 0.\n", par_name);
      return GR_FAIL;
    }
  }

  if (photo_parameter < 0 || photo_parameter > 3) {
    fprintf(stderr, "ERROR: %s must be set to 0, 1, 2, or 3.\n", par_name);
    return GR_FAIL;
  }

  return GR_SUCCESS;
}

extern "C" int local_initialize_chemistry_data(
    chemistry_data *my_chemistry, chemistry_data_storage *my_rates,
    code_units *my_units)
{
  using GRIMPL_NS::Error;
  using GRIMPL_NS::Expected;

  // Here we will default construct an empty RegBuilder
  // -> as we move through this function, we will register various
  //    kinds of rate-related quantities
  // -> if all goes well with initialization, we'll use it to construct
  //    a ratequery::Registry object
  GRIMPL_NS::ratequery::RegBuilder reg_builder;

  /* Better safe than sorry: Initialize everything to NULL/0 */
  initialize_empty_chemistry_data_storage_struct(my_rates);

  if (grackle_verbose) {
    show_version(stdout);
    fprintf(stdout, "Initializing grackle data.\n");
  }

  if (my_chemistry->h2_on_dust != 0) {
    if (grackle_verbose) {
      fprintf(stderr, "ERROR: h2_on_dust parameter has been removed.\n");
      return GR_FAIL;
    }
  }

  /* Set the minimum temperature for using tabulated metal cooling. */
  if (my_chemistry->tabulated_cooling_minimum_temperature < -1.0) {
    if (my_chemistry->metal_chemistry > 0) {
      my_chemistry->tabulated_cooling_minimum_temperature = 1e4;
    }
    else {
      my_chemistry->tabulated_cooling_minimum_temperature = -1.0;
    }
    if (grackle_verbose) {
      fprintf(stdout, "Setting tabulated_cooling_minimum_temperature to %g.\n",
              my_chemistry->tabulated_cooling_minimum_temperature);
    }
  }

  // Check settings required for all dust models and
  // activate dust-related cooling/heating processes.
  if (my_chemistry->dust_chemistry > 0) {

    if (my_chemistry->metal_cooling < 1) {
      fprintf(stderr, "ERROR: dust_chemistry > 0 requires metal_cooling > 0.\n");
      return GR_FAIL;
    }

    if (my_chemistry->photoelectric_heating < 0) {
      my_chemistry->photoelectric_heating = 2;
      if (grackle_verbose) {
        fprintf(stdout, "Dust chemistry enabled, setting photoelectric_heating to 2.\n");
      }
    }

    if (my_chemistry->dust_recombination_cooling < 0) {
      my_chemistry->dust_recombination_cooling = 1;
      if (grackle_verbose) {
        fprintf(stdout, "Dust chemistry enabled, setting dust_recombination_cooling to 1.\n");
      }
    }

  }

  if (my_chemistry->dust_chemistry == 0) {
    if (my_chemistry->photoelectric_heating > 0) {
      fprintf(stderr, "ERROR: photoelectric_heating > 0 requires dust_chemistry > 0.\n");
      return GR_FAIL;
    }

    if (my_chemistry->dust_recombination_cooling > 0) {
      fprintf(stderr, "ERROR: dust_recombination_cooling > 0 requires dust_chemistry > 0.\n");
      return GR_FAIL;
    }
  }

  // Check settings required for Gen Chiaki dust model.
  if (my_chemistry->dust_chemistry == 2) {
    if (my_chemistry->dust_species < 1) {
      fprintf(stderr, "ERROR: dust_chemistry = 2 requires dust_species > 0.\n");
      return GR_FAIL;
    }

    if (my_chemistry->use_dust_density_field == 1) {
      fprintf(stderr, "ERROR: dust_chemistry = 2 requires use_dust_density_field = 0.\n");
      return GR_FAIL;
    }

    if (my_chemistry->metal_chemistry < 1) {
      fprintf(stderr, "ERROR: dust_chemistry = 2 requires metal_chemistry > 0.\n");
      return GR_FAIL;
    }
  }

  if (my_chemistry->metal_chemistry == 1) {
    if (my_chemistry->metal_cooling == 0) {
      fprintf(stderr, "ERROR: metal_chemistry = 1 requires metal_cooling = 1.\n");
      return GR_FAIL;
    }
  }

  if (my_chemistry->primordial_chemistry == 0 &&
      my_chemistry->dust_recombination_cooling > 0) {
    fprintf(stderr, "ERROR: dust_recombination_cooling > 0 requires primordial_chemistry > 0.\n");
    return GR_FAIL;
  }

  // Default photo-electric heating to off if unset.
  if (my_chemistry->photoelectric_heating < 0) {
    my_chemistry->photoelectric_heating = 0;
  }

  // Configure photo rate parameters
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 0),
        my_chemistry->use_HI_ionization,
        "use_HI_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 0),
        my_chemistry->use_HeII_ionization,
        "use_HeII_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 0),
        my_chemistry->use_HeI_ionization,
        "use_HeI_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 1),
        my_chemistry->use_HM_detachment,
        "use_HM_detachment") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 1),
        my_chemistry->use_H2II_dissociation,
        "use_H2II_dissociation") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 1),
        my_chemistry->use_H2I_ionization,
        "use_H2I_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 1),
        my_chemistry->use_H2II_dissociative_ionization,
        "use_H2II_dissociative_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->primordial_chemistry > 1),
        my_chemistry->use_H2I_dissociation,
        "use_H2I_dissociation") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->metal_chemistry == 1),
        my_chemistry->use_CI_ionization,
        "use_CI_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->metal_chemistry == 1),
        my_chemistry->use_OI_ionization,
        "use_OI_ionization") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->metal_chemistry == 1),
        my_chemistry->use_COI_dissociation,
        "use_COI_dissociation") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->metal_chemistry == 1),
        my_chemistry->use_OHI_dissociation,
        "use_OHI_dissociation") == GR_FAIL) {
    return GR_FAIL;
  }
  if (configure_photo_rate_parameter(
        my_chemistry, (my_chemistry->metal_chemistry == 1),
        my_chemistry->use_H2OI_dissociation,
        "use_H2OI_dissociation") == GR_FAIL) {
    return GR_FAIL;
  }

//initialize OpenMP
# ifndef _OPENMP
  if (my_chemistry->omp_nthreads > 1) {
    fprintf(stdout,
            "omp_nthreads can't be set when Grackle isn't compiled with "
            "OPENMP\n");
    return GR_FAIL;
  }
# else /* _OPENMP */
  if (my_chemistry->omp_nthreads < 1) {
    // this is the default behavior (unless the user intervenes)
    my_chemistry->omp_nthreads = omp_get_max_threads();
  }
//number of threads
  omp_set_num_threads( my_chemistry->omp_nthreads );

//schedule
//const int chunk_size = -1;  // determined by default
  const int chunk_size = 1;

//omp_set_schedule( omp_sched_static,  chunk_size );
//omp_set_schedule( omp_sched_dynamic, chunk_size );
  omp_set_schedule( omp_sched_guided,  chunk_size );
//omp_set_schedule( omp_sched_auto,    chunk_size );
# endif

  /* Only allow a units to be one with proper coordinates. */
  if (my_units->comoving_coordinates == FALSE &&
      my_units->a_units != 1.0) {
    fprintf(stderr, "ERROR: a_units must be 1.0 if comoving_coordinates is 0.\n");
    return GR_FAIL;
  }

  // deal with my_chemistry->HydrogenFractionByMass
  // ==============================================
  // - set_default_chemistry_parameters & local_initialize_chemistry_parameters
  //   historically configured my_chemistry such that this member had a value
  //   of 0.76 (the default when primordial_chemistry >= 1). If
  //   primordial_chemistry == 0, this would always silently overwrite the
  //   value in fully tabulated mode. This led to cases where downstream users
  //   might mistakenly think they modified this parameter
  //
  // - New behavior: the member is now initialized to an undefined value
  //   - if the user hasn't changed it, we now set it to the appropriate
  //     default value
  //   - if the user has changed it, the precise handling depends on the choice
  //     of primordial_chemistry

  if (my_chemistry->HydrogenFractionByMass > 1) {
    fprintf(stderr, "ERROR: HydrogenFractionByMass cannot exceed 1.0\n");
    return GR_FAIL;
  } else if (my_chemistry->primordial_chemistry == 0) {
    /* In fully tabulated mode, set H mass fraction according to
       the abundances in Cloudy, which assumes n_He / n_H = 0.1.
       This gives a value of about 0.716. Using the other default value
       of 0.76 will result in negative electron densities at low
       temperature. Below, use X = 1 / (1 + m_He * n_He / n_H). */

    // we precomputed this value (in enhanced precision) rather than compute
    // it on the fly to allow users to directly specify this value (without
    // worrying about round-off issues)
    const double default_Hfrac = 0.715768377353088514;
    // TODO: at some point in the future, we should store the above value as
    //       an attribute of the HDF5 table and read it in directly.

    if (my_chemistry->HydrogenFractionByMass < 0) {
      my_chemistry->HydrogenFractionByMass = default_Hfrac;
    } else if (my_chemistry->HydrogenFractionByMass != default_Hfrac) {
      fprintf(stderr,
              "ERROR: Invalid HydrogenFractionByMass value is specified.\n"
              " -> when primordial_chemistry == 0, the allowed values are\n"
              "    are strictly enforced. You have 2 options: \n"
              "      1. leave the value unset or set it to a negative number\n"
              "         to have it calculated internally as %.18f\n"
              "      2. set the value exactly to the above number\n"
              " -> NOTE: for primordial_chemistry == 0, prior versions of\n"
              "    Grackle would silently overwrite the value of\n"
              "    HydrogenFractionByMass instead of reporting this error\n",
              default_Hfrac);
      return GR_FAIL;
    }
  } else {
    const double default_Hfrac = 0.76;
    if (my_chemistry->HydrogenFractionByMass < 0) {
      my_chemistry->HydrogenFractionByMass = default_Hfrac;
    }
  }

  // it's time to start initializing values in my_rates

  // perform some basic allocations
  my_rates->opaque_storage = new gr_opaque_storage;

  // lets start determining the species that are actually involved in the
  // calculation
  // -> first we need to infer whether any dust grain species are involved
  // -> this is encoded within GrainSpeciesInfo
  if (my_chemistry->dust_chemistry == 2) {
    using GRIMPL_NS::GrainSpeciesInfo;
    GRIMPL_NS::Expected<GrainSpeciesInfo, Error> rslt
        = GrainSpeciesInfo::create(my_chemistry->dust_species);
    if (rslt.has_value()) {
      my_rates->opaque_storage->grain_species_info = new GrainSpeciesInfo(
          std::move(rslt).value());
    } else {
      rslt.error().context_literal("Unable to build GrainSpeciesInfo")
          .write(stderr);
      return GR_FAIL;
    }
  }

  // let's infer information about all species
  // -> species_initialize_info contains queryable information about the species
  //    involved in the reaction network
  // -> note that this allocates some heap memory. However the object (& all of
  //    its contents are deallocated) in the destructor which are invoked at
  //    the end of the current function
  // -> while this is currently a little wasteful, it's probably worth doing
  //    because in the near future, the plan is to use this information to help
  //    with setting up make_consistent (and potentially the step_rate_solvers)
  //    in a dynamic way (i.e. to minimize the number of edits every time a new
  //    species is added)
  Expected<GRIMPL_NS::SpInitializeInfo, Error> species_initialize_info_rslt
      = infer_species_maps(my_chemistry->primordial_chemistry,
                           my_chemistry->metal_chemistry,
                           my_rates->opaque_storage->grain_species_info);
  if (!species_initialize_info_rslt.has_value()) {
    species_initialize_info_rslt.error().context_literal("problem inferring species information")
          .write(stderr);
    return GR_FAIL;
  }
  const GRIMPL_NS::SpInitializeInfo& species_initialize_info 
    = species_initialize_info_rslt.value();
  
  // the following copies some data into the reg_builder (it will get
  // transferred to the registry). If we are worried about the cost of this, we
  // can create a new parameter to disable this behavior
  species_initialize_info.nuclide_model.copy_info_to_RegBuilder(reg_builder);

  // make a deep copy of the species kind map (this is very cheap)
  my_rates->opaque_storage->sp_kind_map =
      species_initialize_info_rslt.value().kind_map;

  // initialize machinery used by Gauss-Seidel
  if (species_initialize_info_rslt.value().name_map.size() > 0) {
    my_rates->opaque_storage->step_gs_dens_updater =
        new GRIMPL_NS::step_gs_detail::DensUpdater(
            species_initialize_info_rslt.value().kind_map);
  }

  // TODO: we should make an effort to start using the information within
  //       species_initialize_info_rslt

  // we may want to rethink where we initialize dust_solver
  // - eventually, we'll want it to be responsible for tracking buffers
  //   pertaining to dust-related rates...
  // - So, we may want to initialize it inside of initialize_rates.
  // - Alternatively, we may want to handle initialization of dust rates
  //   entirely with the dust-solver's factory function (since the relevant
  //   dust rates are tied to dust model)
  //
  // REMINDER: the dust-solver treats dustless-mode as a valid dust-model
  //           (so we ALWAYS initialize a dust-solver)
  {
    using GRIMPL_NS::DustSolver;
    Expected<DustSolver, Error> rslt = DustSolver::create(
        *my_chemistry, my_rates->opaque_storage->grain_species_info);
    if (rslt.has_value()) {
      my_rates->opaque_storage->dust_solver = std::move(rslt).value();
    } else {
      rslt.error().context_literal("Unable to build DustSolver")
          .write(stderr);
      return GR_FAIL;
    }
  }


  double co_length_units, co_density_units;
  if (my_units->comoving_coordinates == TRUE) {
    co_length_units = my_units->length_units;
    co_density_units = my_units->density_units;
  }
  else {
    co_length_units = my_units->length_units *
      my_units->a_value * my_units->a_units;
    co_density_units = my_units->density_units /
      std::pow(my_units->a_value * my_units->a_units, 3.0);
  }


  // Compute rate tables.
  if (grackle::impl::initialize_rates(my_chemistry, my_rates, my_units,
                                      co_length_units, co_density_units,
                                      &reg_builder)
      != GR_SUCCESS) {
    fprintf(stderr, "Error in initialize_rates.\n");
    return GR_FAIL;
  }

  /* Initialize Cloudy cooling. */
  my_rates->cloudy_data_new = 1;
  int read_data;

  /* Primordial tables. */
  read_data = my_chemistry->primordial_chemistry == 0;
  if (grackle::impl::initialize_cloudy_data(
        my_chemistry, my_rates, &my_rates->cloudy_primordial,
        "Primordial", my_units, read_data) != GR_SUCCESS) {
    fprintf(stderr, "Error in initialize_cloudy_data.\n");
    return GR_FAIL;
  }

  /* Metal tables. */
  read_data = my_chemistry->metal_cooling == TRUE;
  if (grackle::impl::initialize_cloudy_data(
        my_chemistry, my_rates, &my_rates->cloudy_metal,
        "Metals", my_units, read_data) != GR_SUCCESS) {
    fprintf(stderr, "Error in initialize_cloudy_data.\n");
    return GR_FAIL;
  }

  /* Initialize UV Background data. */
  if (grackle::impl::initialize_UVbackground_data(my_chemistry, my_rates)
      != GR_SUCCESS) {
    fprintf(stderr, "Error in initialize_UVbackground_data.\n");
    return GR_FAIL;
  }

  /* store a copy of the initial units */
  my_rates->initial_units = *my_units;

  // add some miscellaneous recipes for looking up rates to reg_builder
  if (GRIMPL_NS::ratequery::add_misc_recipies_to_RegBuilder(&reg_builder,
                                                            my_chemistry)
      != GR_SUCCESS){
    return GrPrintAndReturnErr("error in add_misc_recipies_to_RegBuilder");
  }

  // initialize the registry
  my_rates->opaque_storage->registry = new GRIMPL_NS::ratequery::Registry(
    reg_builder.consume_and_build()
  );

  if (grackle_verbose) {
    time_t timer;
    char tstr[80];
    struct tm* tm_info;
    time(&timer);
    tm_info = localtime(&timer);
    strftime(tstr, 26, "%Y-%m-%d %H:%M:%S", tm_info);

    const char* fname = "GRACKLE_INFO";

    FILE *fptr = fopen(fname, "w");
    if (fptr == nullptr) {
      // on posix platforms we could give a more detailed error message
      // - posix (not the C or C++ standard) mandates that `fopen` set errno
      //   upon failure
      // - properly informing the user of the error gets a little "hairy." We
      //   should use POSIX's strerror_r to get the error (since regular
      //   strerror may not be threadsafe). But we would need to account for
      //   the fact that glibc describes an incompatible signature for
      //   strerror_r (https://www.club.cc.cmu.edu/~cmccabe/blog_strerror.html)
      // Since this isn't central to Grackle's functionality, we'll punt on
      // this...
      fprintf(stderr, "Failed to open \"%s\" file (to record config info)\n",
              fname);
      // an argument could be made that we should return with an error
    } else {
      fprintf(fptr, "%s\n", tstr);
      show_version(fptr);
      fprintf(fptr, "Grackle build options:\n");
      auto_show_config(fptr);
      fprintf(fptr, "Grackle build flags:\n");
      auto_show_flags(fptr);
      fprintf(fptr, "Grackle run-time parameters:\n");
      show_parameters(fptr, my_chemistry);
      fclose(fptr);
    }

    fprintf(stdout, "Grackle run-time parameters:\n");
    show_parameters(stdout, my_chemistry);

#   ifdef _OPENMP
    int omp_nthread, omp_chunk_size;
    omp_sched_t omp_schedule;

    omp_get_schedule( &omp_schedule, &omp_chunk_size );
#   pragma omp parallel
#   pragma omp master
    { omp_nthread = omp_get_num_threads(); }

    fprintf( stdout, "OpenMP: on\n" );
    fprintf( stdout, "  num_threads: %d\n", omp_nthread );
    fprintf( stdout, "  schedule: %s\n", ( omp_schedule == omp_sched_static  ) ? "static"  :
                                         ( omp_schedule == omp_sched_dynamic ) ? "dynamic" :
                                         ( omp_schedule == omp_sched_guided  ) ? "guided"  :
                                         ( omp_schedule == omp_sched_auto    ) ? "auto"    :
                                                                                 "unknown" );
    fprintf( stdout, "  chunk size: %d\n", omp_chunk_size );
#   else
    fprintf( stdout, "OpenMP: off\n" );
#   endif
  }

  return GR_SUCCESS;
}

extern "C" int initialize_chemistry_data(code_units *my_units)
{
  if (local_initialize_chemistry_data(grackle_data, &grackle_rates,
                                      my_units) == GR_FAIL) {
    fprintf(stderr, "Error in local_initialize_chemistry_data.\n");
    return GR_FAIL;
  }
  return GR_SUCCESS;
}

// Define helpers for the show_parameters function
// NOTE: it's okay that these functions all begin with an underscore since they
//       each have internal linkage (i.e. they are each declared static)
static void show_field_INT(FILE *fp, const char* field, int val)
{ fprintf(fp, "%-33s = %d\n", field, val); }
static void show_field_DOUBLE(FILE *fp, const char* field, double val)
{ fprintf(fp, "%-33s = %g\n", field, val); }
static void show_field_STRING(FILE *fp, const char* field, const char* val)
{ fprintf(fp, "%-33s = %s\n", field, val); }

// this function writes each field of my_chemistry to fp
static void show_parameters(FILE *fp, chemistry_data *my_chemistry){
  #define ENTRY(FIELD, TYPE, DEFAULT_VAL) \
    show_field_ ## TYPE (fp, #FIELD, my_chemistry->FIELD);
  #include "grackle_chemistry_data_fields.def"
  #undef ENTRY
}

extern "C" int free_chemistry_data(void){
  if (local_free_chemistry_data(grackle_data, &grackle_rates) == GR_FAIL) {
    fprintf(stderr, "Error in local_free_chemistry_data.\n");
    return GR_FAIL;
  }
  return GR_SUCCESS;
}

extern "C" int local_free_chemistry_data(chemistry_data *my_chemistry,
                                         chemistry_data_storage *my_rates) {
  if (my_chemistry->primordial_chemistry > 0) {
    GRACKLE_FREE(my_rates->ceHI);
    GRACKLE_FREE(my_rates->ceHeI);
    GRACKLE_FREE(my_rates->ceHeII);
    GRACKLE_FREE(my_rates->ciHI);
    GRACKLE_FREE(my_rates->ciHeI);
    GRACKLE_FREE(my_rates->ciHeIS);
    GRACKLE_FREE(my_rates->ciHeII);
    GRACKLE_FREE(my_rates->reHII);
    GRACKLE_FREE(my_rates->reHeII1);
    GRACKLE_FREE(my_rates->reHeII2);
    GRACKLE_FREE(my_rates->reHeIII);
    GRACKLE_FREE(my_rates->brem);
    GRACKLE_FREE(my_rates->hyd01k);
    GRACKLE_FREE(my_rates->h2k01);
    GRACKLE_FREE(my_rates->vibh);
    GRACKLE_FREE(my_rates->roth);
    GRACKLE_FREE(my_rates->rotl);
    GRACKLE_FREE(my_rates->GP99LowDensityLimit);
    GRACKLE_FREE(my_rates->GP99HighDensityLimit);

    GRACKLE_FREE(my_rates->HDlte);
    GRACKLE_FREE(my_rates->HDlow);
    GRACKLE_FREE(my_rates->cieco);
    GRACKLE_FREE(my_rates->GAHI);
    GRACKLE_FREE(my_rates->GAH2);
    GRACKLE_FREE(my_rates->GAHe);
    GRACKLE_FREE(my_rates->GAHp);
    GRACKLE_FREE(my_rates->GAel);
    GRACKLE_FREE(my_rates->H2LTE);
    GRACKLE_FREE(my_rates->gas_grain);
    GRACKLE_FREE(my_rates->gas_grain2);

    GRACKLE_FREE(my_rates->k13dd);
    GRACKLE_FREE(my_rates->h2dust);
    GRACKLE_FREE(my_rates->n_cr_n);
    GRACKLE_FREE(my_rates->n_cr_d1);
    GRACKLE_FREE(my_rates->n_cr_d2);
    GRACKLE_FREE(my_rates->h2dustS);
    GRACKLE_FREE(my_rates->h2dustC);
    GRACKLE_FREE(my_rates->grain_growth_rate);
  }

  grackle::impl::free_cloudy_data(&my_rates->cloudy_primordial, my_chemistry,
                                  /* primordial = */ 1);
  grackle::impl::free_cloudy_data(&my_rates->cloudy_metal, my_chemistry,
                                  /* primordial */ 0);
  grackle::impl::free_UVBtable(&my_rates->UVbackground_table);

  if (grackle::impl::free_misc_species_cool_rates(my_chemistry, my_rates) != GR_SUCCESS) {
    fprintf(stderr, "Error in free_metal_chemistry_rates.\n");
    return GR_FAIL;
  }

  delete my_rates->opaque_storage;
  my_rates->opaque_storage = nullptr;

  return GR_SUCCESS;
}

extern "C" int grimpl_check_consistency_(int gr_float_hdrsize) {
  if (gr_float_hdrsize != ((int)sizeof(gr_float))) {
    fprintf(stderr, "ERROR: Inconsistent floating-point precisions.\n"
                    "       size of gr_float in the headers used during compilation = %d\n"
                    "       size of gr_float in the library linked against during runtime = %d\n",
                    gr_float_hdrsize, (int)sizeof(gr_float));
    return GR_FAIL;
  } else {
    return GR_SUCCESS;
  }
}
