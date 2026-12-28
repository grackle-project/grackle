/***********************************************************************
/
/ Example executable using libgrackle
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
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include "sys/time.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#include <grackle.h>

#define mh     1.67262171e-24
#define kboltz 1.3806504e-16

// random fluctuation
#define FLUC( Amp )   ( ( (gr_float)rand()/RAND_MAX )*2.0*Amp - Amp + 1.0 )

// Grackle routines (TAB for tabulated cooling; CHE for non-equilibrium chemistry)
enum Routine_t { TAB_COOL=1, TAB_TIME=2, TAB_TEMP=3, TAB_PRES=4,
                 CHE_COOL=5, CHE_TIME=6, CHE_TEMP=7, CHE_PRES=8, CHE_GAMA=9, CHE_DUST=10 };

// function prototypes
float InvokeGrackle( const Routine_t Routine, const int NThread, const int NIter, const int NCell,
                     const int RSeed, const gr_float D0, const gr_float T0, const gr_float FAmp,
                     code_units *my_units, grackle_field_data *my_fields, double dt_value,
                     gr_float *output );
void CompareResult( const gr_float **Field_t1, const gr_float **Field_tN, const int NCell, const int NField );

enum class RunMode {
  SingleThread, MultiThread, Both
};

static RunMode parse_run_mode_(const char* arg) {
  int mode_arg = atoi(arg);
  switch (mode_arg) {
    case 1: return RunMode::SingleThread;
    case 2: return RunMode::MultiThread;
    case 3: return RunMode::Both;
    default:
      fprintf(stderr,
              "ERROR: -m flag must be 1, 2, or 3 (not: \"%s\")\n;", arg);
      exit( EXIT_FAILURE );
  }
}

struct Config {
  int n_thread;
  int n_iter;
  int n_cell_1d;
};

/// @brief tracks a set of timings
///
/// @note it might be better to replace this with std::map<Routine_t, float>
struct Timings {
  float Cool = 0.0f;
  float Time = 0.0f;
  float Temp = 0.0f;
  float Pres = 0.0f;
  float Gama = 0.0f;
  float Dust = 0.0f;
};


//-------------------------------------------------------------------------------------------------------
// Function    :  main
// Description :  Main function
//
// Note        :  Test different routines in Grackle using single and multiple OpenMP threads
//-------------------------------------------------------------------------------------------------------
int main(int argc, char *argv[])
{
  // set the defaults for the command-line options
  Config conf{
# ifdef _OPENMP
    .n_thread=omp_get_max_threads(),
# else
    .n_thread=1,
# endif
    .n_iter=10,
    .n_cell_1D=16
  };
  RunMode run_mode = RunMode::Both;

  // read the command-line options
  int c;
  while ( (c = getopt(argc, argv, "ht:a:n:m:")) != -1 )
  {
    switch ( c )
    {
      case 't': conf.n_thread  = atoi(optarg);   break;
      case 'a': conf.n_iter    = atoi(optarg);   break;
      case 'n': conf.n_cell_1d  = atoi(optarg);   break;
      case 'm': run_mode = parse_run_mode_(optarg); break;
      case 'h': 
        [[fallthrough]];
      case '?': fprintf( stderr, "usage: %s\n", argv[0] );
                fprintf( stderr, "       %s\n", "[-h (for help)]" );
                fprintf( stderr, "       %s\n", "[-t number of OpenMP threads [max]]" );
                fprintf( stderr, "       %s\n", "[-a number of iterations [10]]" );
                fprintf( stderr, "       %s\n", "[-n number of cells along each direction [16]]" );
                fprintf( stderr, "       %s\n", "[-m (1/2/3) => (single-thread/multi-thread/both) [3]]" );
                exit( 1 );
    }
  }

  if ( conf.n_thread < 1 )
  {
    fprintf( stderr, "ERROR: incorrect input parameter [-t > 1]\n" );
    exit( EXIT_FAILURE );
  }

  if ( conf.n_iter < 1 )
  {
    fprintf( stderr, "ERROR: incorrect input parameter [-a > 1]\n" );
    exit( EXIT_FAILURE );
  }

  if ( conf.n_cell_1d < 1 )
  {
    fprintf( stderr, "ERROR: incorrect input parameter [-n > 1]\n" );
    exit( EXIT_FAILURE );
  }


  char  FileName[100]  = "Table__OMP_Performance";
  const gr_float D0    = 1.0e0;   // background density (in my_units.density_units)
  const gr_float Temp0 = 1.0e3;   // background temperature (in K)
  const gr_float FAmp  = 0.1;     // perturbation amplitude
  const int      RSeed = 123;     // random seed

  Timings time_tab_1, time_tab_N, time_chem_1, time_chem_N;

  // Check the consistency
  if (gr_check_consistency() != GR_SUCCESS) {
    fprintf(stderr, "Error in gr_check_consistency.\n");
    return EXIT_FAILURE;
  }

  // Disable output
  grackle_verbose = 0;

  /*********************************************************************
  / Initial setup of units and chemistry objects.
  / This should be done at simulation start.
  *********************************************************************/

  // Set initial redshift (for internal units).
  double initial_redshift = 0.;

  // First, set up the units system.
  // These are conversions from code units to cgs.
  code_units my_units;
  my_units.comoving_coordinates = 0;    // 1 if cosmological sim, 0 if not
  my_units.density_units        = 1.67e-24;
  my_units.length_units         = 1.0;
  my_units.time_units           = 1.0e12;
  my_units.a_units              = 1.0;  // units for the expansion factor
  // Set expansion factor to 1 for non-cosmological simulation.
  my_units.a_value = 1. / (1. + initial_redshift) / my_units.a_units;
  set_velocity_units(&my_units);

  // Second, create a chemistry object for parameters.  This needs to be a pointer.
  chemistry_data *my_grackle_data;
  my_grackle_data = new chemistry_data;
  if (set_default_chemistry_parameters(my_grackle_data) == 0) {
    fprintf( stderr, "Error in set_default_chemistry_parameters.\n" );
    return 0;
  }

  // Set parameter values for chemistry.
  // Access the parameter storage with the struct you've created
  // or with the grackle_data pointer declared in grackle.h.
  grackle_data->use_grackle            = 1;          // chemistry on
  grackle_data->with_radiative_cooling = 1;          // cooling on
  grackle_data->primordial_chemistry   = 0;          // fully tabulated cooling
  grackle_data->metal_cooling          = 1;          // metal cooling on
  grackle_data->dust_chemistry         = 1;          // dust processes
  grackle_data->UVbackground           = 1;          // UV background on
  grackle_data->grackle_data_file      = "../../input/CloudyData_UVB=HM2012.h5"; // data file
# ifdef _OPENMP
  grackle_data->omp_nthreads           = conf.n_thread;    // number of OpenMP threads
                                                    // (remove this line if Grackle is not compiled with OpenMP support)
# endif

  // Finally, initialize the chemistry object.
  if ( initialize_chemistry_data(&my_units) == 0 ) {
    fprintf( stderr, "Error in initialize_chemistry_data.\n" );
    return EXIT_FAILURE;
  }

  grackle_field_data my_fields_t1, my_fields_tN;
  gr_initialize_field_data(&my_fields_t1);
  gr_initialize_field_data(&my_fields_tN);

  // Set grid dimension and size.
  // grid_start and grid_end are used to ignore ghost zones.
  const int N3        = conf.n_cell_1d*conf.n_cell_1d*conf.n_cell_1d;
  const int grid_rank = 3;

  my_fields_t1.grid_rank = grid_rank;
  my_fields_t1.grid_dimension = new int[grid_rank];
  my_fields_t1.grid_start = new int[grid_rank];
  my_fields_t1.grid_end = new int[grid_rank];
  my_fields_t1.grid_dx = 0.0; // used only for H2 self-shielding approximation

  my_fields_tN.grid_rank = grid_rank;
  my_fields_tN.grid_dimension = new int[grid_rank];
  my_fields_tN.grid_start = new int[grid_rank];
  my_fields_tN.grid_end = new int[grid_rank];
  my_fields_tN.grid_dx = 0.0; // used only for H2 self-shielding approximation

  // If grid rank is less than 3, set the other dimensions,
  // start indices, and end indices to 0.
  for (int i=0; i<3; i++)
  {
    my_fields_t1.grid_dimension[i] = conf.n_cell_1d; // the active dimension not including ghost zones.
    my_fields_t1.grid_start    [i] = 0;
    my_fields_t1.grid_end      [i] = conf.n_cell_1d-1;

    my_fields_tN.grid_dimension[i] = conf.n_cell_1d; // the active dimension not including ghost zones.
    my_fields_tN.grid_start    [i] = 0;
    my_fields_tN.grid_end      [i] = conf.n_cell_1d-1;
  }

  // Allocate field arrays. (t1/tN for single-/multi-thread results)
  gr_float *cooling_time_t1, *temperature_t1, *pressure_t1, *gamma_t1, *dust_temperature_t1;
  gr_float *cooling_time_tN, *temperature_tN, *pressure_tN, *gamma_tN, *dust_temperature_tN;

  my_fields_t1.density          = new gr_float[N3];
  my_fields_t1.x_velocity       = new gr_float[N3];
  my_fields_t1.y_velocity       = new gr_float[N3];
  my_fields_t1.z_velocity       = new gr_float[N3];
  my_fields_t1.metal_density    = new gr_float[N3];
  my_fields_t1.internal_energy  = new gr_float[N3];

  my_fields_t1.HI_density       = new gr_float[N3];
  my_fields_t1.HII_density      = new gr_float[N3];
  my_fields_t1.HeI_density      = new gr_float[N3];
  my_fields_t1.HeII_density     = new gr_float[N3];
  my_fields_t1.HeIII_density    = new gr_float[N3];
  my_fields_t1.e_density        = new gr_float[N3];
  my_fields_t1.HM_density       = new gr_float[N3];
  my_fields_t1.H2I_density      = new gr_float[N3];
  my_fields_t1.H2II_density     = new gr_float[N3];
  my_fields_t1.DI_density       = new gr_float[N3];
  my_fields_t1.DII_density      = new gr_float[N3];
  my_fields_t1.HDI_density      = new gr_float[N3];
  my_fields_t1.volumetric_heating_rate = NULL;
  my_fields_t1.specific_heating_rate   = NULL;
  my_fields_t1.RT_heating_rate         = NULL;

  cooling_time_t1  = new gr_float[N3];
  temperature_t1   = new gr_float[N3];
  pressure_t1      = new gr_float[N3];
  gamma_t1         = new gr_float[N3];
  dust_temperature_t1 = new gr_float[N3];

  my_fields_tN.density          = my_fields_t1.density;
  my_fields_tN.x_velocity       = my_fields_t1.x_velocity;
  my_fields_tN.y_velocity       = my_fields_t1.y_velocity;
  my_fields_tN.z_velocity       = my_fields_t1.z_velocity;
  my_fields_tN.metal_density    = my_fields_t1.metal_density;
  my_fields_tN.internal_energy  = my_fields_t1.internal_energy;

  my_fields_tN.HI_density       = new gr_float[N3];
  my_fields_tN.HII_density      = new gr_float[N3];
  my_fields_tN.HeI_density      = new gr_float[N3];
  my_fields_tN.HeII_density     = new gr_float[N3];
  my_fields_tN.HeIII_density    = new gr_float[N3];
  my_fields_tN.e_density        = new gr_float[N3];
  my_fields_tN.HM_density       = new gr_float[N3];
  my_fields_tN.H2I_density      = new gr_float[N3];
  my_fields_tN.H2II_density     = new gr_float[N3];
  my_fields_tN.DI_density       = new gr_float[N3];
  my_fields_tN.DII_density      = new gr_float[N3];
  my_fields_tN.HDI_density      = new gr_float[N3];
  my_fields_tN.volumetric_heating_rate = NULL;
  my_fields_tN.specific_heating_rate   = NULL;
  my_fields_tN.RT_heating_rate         = NULL;

  cooling_time_tN  = new gr_float[N3];
  temperature_tN   = new gr_float[N3];
  pressure_tN      = new gr_float[N3];
  gamma_tN         = new gr_float[N3];
  dust_temperature_tN = new gr_float[N3];

  // set temperature units and other constants
  const double temperature_units = get_temperature_units(&my_units);
  const gr_float T0 = Temp0 / temperature_units;
  const double   dt = 3.15e7 * 1e6 / my_units.time_units;

  // initialize random seed
  srand( RSeed );
  
  // initialize input fields
  // fields to be updated are reset by InvokeGrackle to ensure the same input fields
  for (int i=0; i<N3; i++)
  {
    my_fields_t1.density      [i] = D0*FLUC(FAmp);
    my_fields_t1.metal_density[i] = grackle_data->SolarMetalFractionByMass *
      my_fields_t1.density[i] * FLUC(FAmp);
    my_fields_t1.x_velocity   [i] = 0.0; // velocity are not useful currently
    my_fields_t1.y_velocity   [i] = 0.0;
    my_fields_t1.z_velocity   [i] = 0.0;
  }


  /*********************************************************************
  / 1. Tabulated cooling 
  *********************************************************************/

  // 1-1. Evolve tabulated cooling for dt
  fprintf( stdout, "Calculating cooling (tabulated) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_tab_1.Cool
      = InvokeGrackle( TAB_COOL, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, NULL );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_tab_N.Cool
      = InvokeGrackle( TAB_COOL, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, NULL );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { my_fields_t1.internal_energy };
    const gr_float *Field_tN[NField] = { my_fields_tN.internal_energy };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 1-2. Calculate cooling time
  fprintf( stdout, "Calculating cooling time (tabulated) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_tab_1.Time
      = InvokeGrackle( TAB_TIME, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, cooling_time_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_tab_N.Time
      = InvokeGrackle( TAB_TIME, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, cooling_time_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { cooling_time_t1 };
    const gr_float *Field_tN[NField] = { cooling_time_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 1-3. Calculate temperature
  fprintf( stdout, "Calculating temperature (tabulated) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_tab_1.Temp
      = InvokeGrackle( TAB_TEMP, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, temperature_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_tab_N.Temp
      = InvokeGrackle( TAB_TEMP, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, temperature_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { temperature_t1 };
    const gr_float *Field_tN[NField] = { temperature_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 1-4. Calculate pressure
  fprintf( stdout, "Calculating pressure (tabulated) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_tab_1.Pres
      = InvokeGrackle( TAB_PRES, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, pressure_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_tab_N.Pres
      = InvokeGrackle( TAB_PRES, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, pressure_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { pressure_t1 };
    const gr_float *Field_tN[NField] = { pressure_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }



  /*********************************************************************
  / 2. Non-equilibrium chemistry network
  *********************************************************************/

  // Set parameter values for chemistry and initialize the chemistry object again
  grackle_data->primordial_chemistry = 3;  // molecular network with H, He, D

  if ( initialize_chemistry_data(&my_units) == 0 ) {
    fprintf( stderr, "Error in initialize_chemistry_data.\n" );
    return EXIT_FAILURE;
  }

  // 2-1. Evolve chemistry for dt
  fprintf( stdout, "Calculating cooling (non-equilibrium chemistry) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_chem_1.Cool
      = InvokeGrackle( CHE_COOL, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, NULL );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_chem_N.Cool
      = InvokeGrackle( CHE_COOL, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, NULL );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 13;
    const gr_float *Field_t1[NField] =
     { my_fields_t1.HI_density, my_fields_t1.HeI_density, my_fields_t1.HII_density,
       my_fields_t1.HM_density, my_fields_t1.HeII_density, my_fields_t1.HeIII_density,
       my_fields_t1.H2I_density, my_fields_t1.H2II_density, my_fields_t1.DI_density,
       my_fields_t1.DII_density, my_fields_t1.HDI_density, my_fields_t1.e_density,
       my_fields_t1.internal_energy };
    const gr_float *Field_tN[NField] =
     { my_fields_tN.HI_density, my_fields_tN.HeI_density, my_fields_tN.HII_density,
       my_fields_tN.HM_density, my_fields_tN.HeII_density, my_fields_tN.HeIII_density,
       my_fields_tN.H2I_density, my_fields_tN.H2II_density, my_fields_tN.DI_density,
       my_fields_tN.DII_density, my_fields_tN.HDI_density, my_fields_tN.e_density,
       my_fields_tN.internal_energy };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 2-2. Calculate cooling time
  fprintf( stdout, "Calculating cooling time (non-equilibrium chemistry) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_chem_1.Time
      = InvokeGrackle( CHE_TIME, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, cooling_time_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_chem_N.Time
      = InvokeGrackle( CHE_TIME, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, cooling_time_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { cooling_time_t1 };
    const gr_float *Field_tN[NField] = { cooling_time_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 2-3. Calculate temperature
  fprintf( stdout, "Calculating temperature (non-equilibrium chemistry) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_chem_1.Temp
      = InvokeGrackle( CHE_TEMP, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, temperature_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_chem_N.Temp
      = InvokeGrackle( CHE_TEMP, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, temperature_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { temperature_t1 };
    const gr_float *Field_tN[NField] = { temperature_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 2-4. Calculate pressure
  fprintf( stdout, "Calculating pressure (non-equilibrium chemistry) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_chem_1.Pres
      = InvokeGrackle( CHE_PRES, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, pressure_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_chem_N.Pres
      = InvokeGrackle( CHE_PRES, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, pressure_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { pressure_t1 };
    const gr_float *Field_tN[NField] = { pressure_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }


  // 2-5. Calculate gamma 
  fprintf( stdout, "Calculating gamma (non-equilibrium chemistry) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_chem_1.Gama
      = InvokeGrackle( CHE_GAMA, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, gamma_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_chem_N.Gama
      = InvokeGrackle( CHE_GAMA, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, gamma_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { gamma_t1 };
    const gr_float *Field_tN[NField] = { gamma_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }

  // 2-6. Calculate dust temperature
  fprintf( stdout, "Calculating dust temperature (non-equilibrium chemistry) ...\n" ); fflush( stdout );

  // single-thread
  if ( (run_mode == RunMode::SingleThread) || (run_mode == RunMode::Both) )
  {
    time_chem_1.Dust
      = InvokeGrackle( CHE_DUST, 1, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_t1, dt, dust_temperature_t1 );
  }

  // multi-thread
  if ( (run_mode == RunMode::MultiThread) || (run_mode == RunMode::Both) )
  {
    time_chem_N.Dust
      = InvokeGrackle( CHE_DUST, conf.n_thread, conf.n_iter, N3, RSeed, D0, T0, FAmp,
                       &my_units, &my_fields_tN, dt, dust_temperature_tN );
  }

  // check results
  if ( run_mode == RunMode::Both )
  {
    const int NField = 1;
    const gr_float *Field_t1[NField] = { dust_temperature_t1 };
    const gr_float *Field_tN[NField] = { dust_temperature_tN };

    CompareResult( Field_t1, Field_tN, N3, NField );
  }

  // record header
  if ( fopen(FileName,"r") == NULL )
  {
    FILE *File = fopen( FileName, "w" );

    fprintf( File, "#NC          = # of cells in each grid\n" );
    fprintf( File, "#NI          = # of iterations for estimating the average performance\n" );
    fprintf( File, "#NT          = # of OpenMP threads\n" );
    fprintf( File, "\n" );
    fprintf( File, "#Cool        = cooling\n" );
    fprintf( File, "#Time        = cooling time\n" );
    fprintf( File, "#Temp        = temperature\n" );
    fprintf( File, "#Pres        = pressure\n" );
    fprintf( File, "#Gama        = ratio of specific heat (gamma)\n" );
    fprintf( File, "#Dust        = dust temperature\n" );
    fprintf( File, "#Ratio       = multi-thread performance / single-thread performance\n" );
    fprintf( File, "\n" );
    fprintf( File, "#T/C         = for tabulated / 12-species chemistry network\n" );
    fprintf( File, "#_t1/_tN     = single-/multi-thread performance in [# of cells / sec]\n" );
    fprintf( File, "\n" );
    fprintf( File, "#Precision   = %s\n", (sizeof(gr_float)==4)?"single":"double" );
    fprintf( File, "#Density     = %13.7e g/cm^3\n", D0*my_units.density_units );
    fprintf( File, "#Temperature = %13.7e K\n",      Temp0 );
    fprintf( File, "#====================================================================================================\n" );
    fprintf( File, "\n" );
    fprintf( File, "#%6s  %3s  %3s", "NC", "NI", "NT" );
    fprintf( File, "  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s",
             "CoolT_t1", "CoolT_tN", "Ratio", "TimeT_t1", "TimeT_tN", "Ratio",
             "TempT_t1", "TempT_tN", "Ratio", "PresT_t1", "PresT_tN", "Ratio" );
    fprintf( File, "  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s  %8s",
             "CoolC_t1", "CoolC_tN", "Ratio", "TimeC_t1", "TimeC_tN", "Ratio",
             "TempC_t1", "TempC_tN", "Ratio", "PresC_t1", "PresC_tN", "Ratio" );
    fprintf( File, "  %8s  %8s  %8s",
             "GamaC_t1", "GamaC_tN", "Ratio" );
    fprintf( File, "  %8s  %8s  %8s",
             "DustC_t1", "DustC_tN", "Ratio" );
    fprintf( File, "\n" );

    fclose( File );
  }

  // record performance
  FILE *File = fopen( FileName, "a" );
  fprintf( File, "%7d  %3d  %3d", N3, conf.n_iter, conf.n_thread );
  fprintf( File, "  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e",
           N3/time_tab_1.Cool, N3/time_tab_N.Cool, time_tab_1.Cool/time_tab_N.Cool,
           N3/time_tab_1.Time, N3/time_tab_N.Time, time_tab_1.Time/time_tab_N.Time,
           N3/time_tab_1.Temp, N3/time_tab_N.Temp, time_tab_1.Temp/time_tab_N.Temp,
           N3/time_tab_1.Pres, N3/time_tab_N.Pres, time_tab_1.Pres/time_tab_N.Pres );
  fprintf( File, "  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e  %8.2e",
           N3/time_chem_1.Cool, N3/time_chem_N.Cool, time_chem_1.Cool/time_chem_N.Cool,
           N3/time_chem_1.Time, N3/time_chem_N.Time, time_chem_1.Time/time_chem_N.Time,
           N3/time_chem_1.Temp, N3/time_chem_N.Temp, time_chem_1.Temp/time_chem_N.Temp,
           N3/time_chem_1.Pres, N3/time_chem_N.Pres, time_chem_1.Pres/time_chem_N.Pres );
  fprintf( File, "  %8.2e  %8.2e  %8.2e",
           N3/time_chem_1.Gama, N3/time_chem_N.Gama, time_chem_1.Gama/time_chem_N.Gama );
  fprintf( File, "  %8.2e  %8.2e  %8.2e",
           N3/time_chem_1.Dust, N3/time_chem_N.Dust, time_chem_1.Dust/time_chem_N.Dust );
  fprintf( File, "\n" );
  fclose( File );


  delete [] my_fields_t1.density;
  delete [] my_fields_t1.x_velocity;
  delete [] my_fields_t1.y_velocity;
  delete [] my_fields_t1.z_velocity;
  delete [] my_fields_t1.metal_density;

  delete [] my_fields_t1.HI_density;
  delete [] my_fields_t1.HII_density;
  delete [] my_fields_t1.HeI_density;
  delete [] my_fields_t1.HeII_density;
  delete [] my_fields_t1.HeIII_density;
  delete [] my_fields_t1.e_density;
  delete [] my_fields_t1.HM_density;
  delete [] my_fields_t1.H2I_density;
  delete [] my_fields_t1.H2II_density;
  delete [] my_fields_t1.DI_density;
  delete [] my_fields_t1.DII_density;
  delete [] my_fields_t1.HDI_density;
  delete [] my_fields_t1.internal_energy;

  delete [] cooling_time_t1;
  delete [] temperature_t1;
  delete [] pressure_t1;
  delete [] gamma_t1;
  delete [] dust_temperature_t1;

  delete [] my_fields_tN.HI_density;
  delete [] my_fields_tN.HII_density;
  delete [] my_fields_tN.HeI_density;
  delete [] my_fields_tN.HeII_density;
  delete [] my_fields_tN.HeIII_density;
  delete [] my_fields_tN.e_density;
  delete [] my_fields_tN.HM_density;
  delete [] my_fields_tN.H2I_density;
  delete [] my_fields_tN.H2II_density;
  delete [] my_fields_tN.DI_density;
  delete [] my_fields_tN.DII_density;
  delete [] my_fields_tN.HDI_density;

  delete [] cooling_time_tN;
  delete [] temperature_tN;
  delete [] pressure_tN;
  delete [] gamma_tN;
  delete [] dust_temperature_tN;

  return EXIT_SUCCESS;

} // FUNCTION : main



//-------------------------------------------------------------------------------------------------------
// Function    :  InvokeGrackle
// Description :  Invoke different routines in Grackle
//
// Note        :  1. The pointer "output" is used to store the updated
//                   cooling_time/pressure/temperature/gamma
//                2. Several input fields are reinitialized here to ensure they are the same
//                   when comparing single- and multi-threads results
//
// Return      :  Elapsed time
//-------------------------------------------------------------------------------------------------------
float InvokeGrackle( const Routine_t Routine, const int NThread, const int NIter, const int NCell,
                     const int RSeed, const gr_float D0, const gr_float T0, const gr_float FAmp,
                     code_units *my_units, grackle_field_data *my_fields, double dt,
                     gr_float *output )
{

  fprintf( stdout, "   Number of threads = %2d ... ", NThread ); fflush( stdout );

  const gr_float tiny_number = 1.e-20;
  timeval tv1, tv2;   // timing variables
  int     ChkErr;

  // set the number of OpenMP thread
  // Note that for real applications one does not need to invoke "omp_set_num_threads"
  // explicitly. Instead one should set "grackle_data->omp_nthreads" and then call
  // "initialize_chemistry_data".
# ifdef _OPENMP
  omp_set_num_threads( NThread );
# endif

  // reset random seed to ensure the same input fields
  srand( RSeed+(int)Routine );

  gettimeofday( &tv1, NULL );

  for (int t=0; t<NIter; t++)
  {
    switch ( Routine )
    {
      case TAB_COOL:
        // initialize density to fix the round-off errors for comoving coord.
        if ( my_units->comoving_coordinates == 1 )
        for (int i=0; i<NCell; i++)
        {
          my_fields->density      [i] = D0*FLUC(FAmp);
          my_fields->metal_density[i] = grackle_data->SolarMetalFractionByMass *
            my_fields->density[i] * FLUC(FAmp);
        }

        // initialize the fields to be updated
        for (int i=0; i<NCell; i++) my_fields->internal_energy[i] = T0*FLUC(FAmp);

        ChkErr = solve_chemistry( my_units, my_fields, dt );
        break;

      case TAB_TIME:
        // initialize density to fix the round-off errors for comoving coord.
        if ( my_units->comoving_coordinates == 1 )
        for (int i=0; i<NCell; i++)
        {
          my_fields->density      [i] = D0*FLUC(FAmp);
          my_fields->metal_density[i] = grackle_data->SolarMetalFractionByMass *
            my_fields->density[i] * FLUC(FAmp);
        }

        ChkErr = calculate_cooling_time( my_units, my_fields, output );
        break;

      case TAB_TEMP:
        // initialize density to fix the round-off errors for comoving coord.
        if ( my_units->comoving_coordinates == 1 )
        for (int i=0; i<NCell; i++)
        {
          my_fields->density      [i] = D0*FLUC(FAmp);
          my_fields->metal_density[i] = grackle_data->SolarMetalFractionByMass *
            my_fields->density[i] * FLUC(FAmp);
        }

        ChkErr = calculate_temperature( my_units, my_fields, output );
        break;

      case TAB_PRES:
        ChkErr =  calculate_pressure( my_units, my_fields, output );
        break;

      case CHE_COOL:
        // initialize density to fix the round-off errors for comoving coord.
        if ( my_units->comoving_coordinates == 1 )
        for (int i=0; i<NCell; i++)
        {
          my_fields->density      [i] = D0*FLUC(FAmp);
          my_fields->metal_density[i] = grackle_data->SolarMetalFractionByMass *
            my_fields->density[i] * FLUC(FAmp);
        }

        // initialize the fields to be updated
        for (int i=0; i<NCell; i++)
        {
          my_fields->HI_density   [i] = grackle_data->HydrogenFractionByMass * my_fields->density[i];
          my_fields->HeI_density  [i] = my_fields->density[i] - my_fields->HI_density[i];
          my_fields->HII_density  [i] = tiny_number * my_fields->density[i];
          my_fields->HM_density   [i] = tiny_number * my_fields->density[i];
          my_fields->HeII_density [i] = tiny_number * my_fields->density[i];
          my_fields->HeIII_density[i] = tiny_number * my_fields->density[i];
          my_fields->H2I_density  [i] = tiny_number * my_fields->density[i];
          my_fields->H2II_density [i] = tiny_number * my_fields->density[i];
          my_fields->DI_density   [i] = 2.0*3.4e-5  * my_fields->density[i];
          my_fields->DII_density  [i] = tiny_number * my_fields->density[i];
          my_fields->HDI_density  [i] = tiny_number * my_fields->density[i];
          my_fields->e_density    [i] = tiny_number * my_fields->density[i];
          my_fields->internal_energy[i] = T0*FLUC(FAmp);
        }

        ChkErr = solve_chemistry( my_units, my_fields, dt );
        break;

      case CHE_TIME:
        // initialize density to fix the round-off errors for comoving coord.
        if ( my_units->comoving_coordinates == 1 )
        for (int i=0; i<NCell; i++)
        {
          my_fields->density      [i] = D0*FLUC(FAmp);
          my_fields->metal_density[i] = grackle_data->SolarMetalFractionByMass *
            my_fields->density[i] * FLUC(FAmp);
        }

        ChkErr = calculate_cooling_time( my_units, my_fields, output );
        break;

      case CHE_TEMP:
        ChkErr = calculate_temperature( my_units, my_fields, output );
        break;

      case CHE_PRES:
        ChkErr = calculate_pressure( my_units, my_fields, output );
        break;

      case CHE_GAMA:
        ChkErr = calculate_gamma( my_units, my_fields, output );
        break;

      case CHE_DUST:
        ChkErr = calculate_dust_temperature( my_units, my_fields, output );
        break;

      default:
        fprintf( stderr, "ERROR: unknown Grackle routine (%d) !!\n", Routine );
        exit( EXIT_FAILURE );
    } // switch ( Routine )

    if ( ChkErr == 0 )
    {
      fprintf( stderr, "ERROR: routine %u !!\n", Routine );
      return EXIT_FAILURE;
    }
  } // for (int t=0; t<NIter; t++)

  gettimeofday( &tv2, NULL );

  fprintf( stdout, "done\n" ); fflush( stdout );

  // return the average elapsed time in seconds
  return ( ( tv2.tv_sec*1000000 + tv2.tv_usec )
          -( tv1.tv_sec*1000000 + tv1.tv_usec ) )*1.0e-6/(float)NIter;

} // FUNCTION : InvokeGrackle



//-------------------------------------------------------------------------------------------------------
// Function    :  CompareResult
// Description :  Compare the single- and multi-threads results
//
// Note        :  1. We expect even the round-off errors are the same
//                2. Program will be terminated if any inconsistency is found
//-------------------------------------------------------------------------------------------------------
void CompareResult( const gr_float **Field_t1, const gr_float **Field_tN, const int NCell, const int NField )
{

    fprintf( stdout, "   Checking results ... " ); fflush( stdout );

    for (int v=0; v<NField; v++)
    for (int i=0; i<NCell; i++)
    {
      // we expect even the round-off errors are the same
      if ( Field_t1[v][i] != Field_tN[v][i] )
      {
        fprintf( stderr, "\nERROR: inconsistent results for field %d, cell %d\n", v, i );
        fprintf( stderr, "   single-thread %21.14e, multi-thread %21.14e, error %21.14e !!\n\n",
                 Field_t1[v][i], Field_tN[v][i], fabs(Field_tN[v][i]-Field_t1[v][i])/fabs(Field_t1[v][i]) );
        exit( EXIT_FAILURE );
      }
    }

    fprintf( stdout, "passed\n" ); fflush( stdout );

} // FUNCTION : CompareResult
