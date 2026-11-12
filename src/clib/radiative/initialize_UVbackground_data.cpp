/***********************************************************************
/
/ Initialize UV background data
/
/
/ Copyright (c) 2013, Enzo/Grackle Development Team.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this
/ software.
************************************************************************/

#include <cstdio>
#include <vector>
#include "hdf5.h"
#include "grackle.h"
#include "grackle_macros.h"  // FLOAT_UNDEFINED
#include "LUT.hpp"
#include "ratequery.hpp"
#include "support/expected.hpp"
#include "support/h5io.hpp"

#include "./initialize_UVbackground_data.hpp"


/// Initializes an empty #UVBtable struct with zeros and nullptrs.
static void initialize_empty_UVBtable_struct(UVBtable *table)
{
  table->Nz     = 0LL;
  table->z      = nullptr;
  table->k24    = nullptr;
  table->k25    = nullptr;
  table->k26    = nullptr;
  table->k27    = nullptr;
  table->k28    = nullptr;
  table->k29    = nullptr;
  table->k30    = nullptr;
  table->k31    = nullptr;
  table->kphCI  = nullptr;
  table->kphOI  = nullptr;
  table->kdissCO = nullptr;
  table->kdissOH = nullptr;
  table->kdissH2O = nullptr;
  table->piHI   = nullptr;
  table->piHeI  = nullptr;
  table->piHeII = nullptr;
  table->crsHI  = nullptr;
  table->crsHeII = nullptr;
  table->crsHeI = nullptr;
}

namespace GRIMPL_NAMESPACE_DECL {

// Initialize UV Background data
int initialize_UVbackground_data(chemistry_data *my_chemistry,
                                 chemistry_data_storage *my_rates)
{
  initialize_empty_UVBtable_struct(&my_rates->UVbackground_table);

  // Return if no UV background selected or using fully tabulated cooling.
  if (my_chemistry->UVbackground == 0 ||
      my_chemistry->primordial_chemistry == 0)
    return GR_SUCCESS;


  if (grackle_verbose)
    std::fprintf(stdout, "Initializing UV background.\n");


  // Read in UV background data from hdf5 file.
  if (grackle_verbose)
    std::fprintf(stdout, "Reading UV background data from %s.\n",
            my_chemistry->grackle_data_file);
  hid_t file_id = H5Fopen(my_chemistry->grackle_data_file,
                          H5F_ACC_RDONLY, H5P_DEFAULT);


  // Read Info dataset
  std::optional<std::string> maybe_str = h5io::read_str_dataset(file_id, "/UVBRates/Info");
  if (!maybe_str.has_value()) {
    std::fprintf(stderr, "Error loading \"/UVBRates/Info\" dataset in %s.\n",
                 my_chemistry->grackle_data_file);
    return GR_FAIL;
  }
  std::string info_string = maybe_str.value();

  // Open redshift dataset and get number of elements

  const std::optional<h5io::ArrayShape> maybe_shape
    = h5io::read_dataset_shape(file_id, "/UVBRates/z");
  if (!maybe_shape.has_value()) {
    return GR_FAIL; // error messages are already printed
  } else if (maybe_shape->ndim != 1 || maybe_shape->shape[0] < 0) {
    std::fprintf(
        stderr,
        "Redshift dataset (\"/UVBRates/z\") in %s has inappropriate shape\n",
        my_chemistry->grackle_data_file);
    return GR_FAIL;
  }
  h5io::ArrayShape common_shape = *maybe_shape;

  long long Nz = static_cast<long long>(common_shape.shape[0]);

  // Now allocate memory for UV background table.
  my_rates->UVbackground_table.Nz = Nz;

  my_rates->UVbackground_table.z = new double[Nz];
  my_rates->UVbackground_table.k24 = new double[Nz];
  my_rates->UVbackground_table.k25 = new double[Nz];
  my_rates->UVbackground_table.k26 = new double[Nz];

  if (my_chemistry->primordial_chemistry > 1) {
    my_rates->UVbackground_table.k27 = new double[Nz];
    my_rates->UVbackground_table.k28 = new double[Nz];
    my_rates->UVbackground_table.k29 = new double[Nz];
    my_rates->UVbackground_table.k30 = new double[Nz];
    my_rates->UVbackground_table.k31 = new double[Nz];
  }

  if (my_chemistry->metal_chemistry > 0) {
    my_rates->UVbackground_table.kphCI = new double[Nz];
    my_rates->UVbackground_table.kphOI = new double[Nz];
    my_rates->UVbackground_table.kdissCO = new double[Nz];
    my_rates->UVbackground_table.kdissOH = new double[Nz];
    my_rates->UVbackground_table.kdissH2O = new double[Nz];
  }

  my_rates->UVbackground_table.piHI = new double[Nz];
  my_rates->UVbackground_table.piHeII = new double[Nz];
  my_rates->UVbackground_table.piHeI = new double[Nz];

  if (my_chemistry->self_shielding_method > 0){
    my_rates->UVbackground_table.crsHI   = new double[Nz];
    my_rates->UVbackground_table.crsHeII = new double[Nz];
    my_rates->UVbackground_table.crsHeI  = new double[Nz];
  }


  // Now read everything.

  using h5io::read_dataset;

  // *** Redshift ***
  if(! read_dataset(file_id, "/UVBRates/z",
                    my_rates->UVbackground_table.z,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset 'z' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }

  // *** k24 ***
  if(! read_dataset(file_id, "/UVBRates/Chemistry/k24",
                    my_rates->UVbackground_table.k24,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k24' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }

  // *** k25 ***
  if(! read_dataset(file_id, "/UVBRates/Chemistry/k25",
                    my_rates->UVbackground_table.k25,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k25' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }

  // *** k26 ***
  if(! read_dataset(file_id, "/UVBRates/Chemistry/k26",
                    my_rates->UVbackground_table.k26,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k26' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }

  if (my_chemistry->primordial_chemistry > 1) {

    // *** k27 ***
    if(! read_dataset(file_id, "/UVBRates/Chemistry/k27",
                      my_rates->UVbackground_table.k27,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k27' in %s.\n",
              my_chemistry->grackle_data_file);
      return GR_FAIL;
    }

    // *** k28 ***
    if(! read_dataset(file_id, "/UVBRates/Chemistry/k28",
                      my_rates->UVbackground_table.k28,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k28' in %s.\n",
              my_chemistry->grackle_data_file);
      return GR_FAIL;
    }

    // *** k29 ***
    if(! read_dataset(file_id, "/UVBRates/Chemistry/k29",
                      my_rates->UVbackground_table.k29,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k29' in %s.\n",
              my_chemistry->grackle_data_file);
      return GR_FAIL;
    }

    // *** k30 ***
    if(! read_dataset(file_id, "/UVBRates/Chemistry/k30",
                      my_rates->UVbackground_table.k30,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k30' in %s.\n",
              my_chemistry->grackle_data_file);
      return GR_FAIL;
    }

    // *** k31 ***
    if(! read_dataset(file_id, "/UVBRates/Chemistry/k31",
                      my_rates->UVbackground_table.k31,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/Chemistry/k31' in %s.\n",
              my_chemistry->grackle_data_file);
      return GR_FAIL;
    }

  }

  if (my_chemistry->metal_chemistry > 0) {

    // *** kphCI, kphOI, kdissCO, kdissOH & kdissH2O ***
    // For backward compatibility with UV background tables that predate the
    // metal photo-ionization/photo-dissociation rates, missing datasets are
    // not an error: the rates are set to zero and a warning is printed.
    const char* metal_dset_names[] = {"/UVBRates/Chemistry/kphCI",
                                      "/UVBRates/Chemistry/kphOI",
                                      "/UVBRates/Chemistry/kdissCO",
                                      "/UVBRates/Chemistry/kdissOH",
                                      "/UVBRates/Chemistry/kdissH2O"};
    double* metal_dset_buffers[] = {my_rates->UVbackground_table.kphCI,
                                    my_rates->UVbackground_table.kphOI,
                                    my_rates->UVbackground_table.kdissCO,
                                    my_rates->UVbackground_table.kdissOH,
                                    my_rates->UVbackground_table.kdissH2O};
    for (int idset = 0; idset < 5; idset++) {
      if (H5Lexists(file_id, metal_dset_names[idset], H5P_DEFAULT) <= 0) {
        std::fprintf(stderr,
                "WARNING: dataset '%s' not found in %s.\n"
                "         The corresponding UV background rate will be set "
                "to zero.\n",
                metal_dset_names[idset], my_chemistry->grackle_data_file);
        for (long long iz = 0; iz < Nz; iz++) {
          metal_dset_buffers[idset][iz] = 0.;
        }
      } else if (! read_dataset(file_id, metal_dset_names[idset],
                                metal_dset_buffers[idset],
                                /* expected_shape = */ &common_shape) ) {
        std::fprintf(stderr, "Error reading dataset '%s' in %s.\n",
                metal_dset_names[idset], my_chemistry->grackle_data_file);
        return GR_FAIL;
      }
    }

  }

  // *** piHI ***
  if(! read_dataset(file_id, "/UVBRates/Photoheating/piHI",
                    my_rates->UVbackground_table.piHI,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset '/UVBRates/Photoheating/piHI' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }

  // *** piHeII ***
  if(! read_dataset(file_id, "/UVBRates/Photoheating/piHeII",
                    my_rates->UVbackground_table.piHeII,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset '/UVBRates/Photoheating/piHeII' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }

  // *** piHeI ***
  if(! read_dataset(file_id, "/UVBRates/Photoheating/piHeI",
                    my_rates->UVbackground_table.piHeI,
                    /* expected_shape = */ &common_shape) ) {
    std::fprintf(stderr, "Error reading dataset '/UVBRates/Photoheating/piHeI' in %s.\n",
            my_chemistry->grackle_data_file);
    return GR_FAIL;
  }


  if (my_chemistry->self_shielding_method > 0) {
    // *** crsHI ***
    if(! read_dataset(file_id, "/UVBRates/CrossSections/hi_avg_crs",
                      my_rates->UVbackground_table.crsHI,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/CrossSections/hi_avg_crs' in %s.\n",
              my_chemistry->grackle_data_file);
      std::fprintf(stderr, "In order to use self-shielding, you must use the shielding datasets\n");
      return GR_FAIL;
    }

    // *** crsHeII ***
    if(! read_dataset(file_id, "/UVBRates/CrossSections/heii_avg_crs",
                      my_rates->UVbackground_table.crsHeII,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/CrossSections/heii_avg_crs' in %s.\n",
              my_chemistry->grackle_data_file);
      std::fprintf(stderr, "In order to use self-shielding, you must use the shielding datasets\n");
      return GR_FAIL;
    }

    // *** crsHeI ***
    if(! read_dataset(file_id, "/UVBRates/CrossSections/hei_avg_crs",
                      my_rates->UVbackground_table.crsHeI,
                      /* expected_shape = */ &common_shape) ) {
      std::fprintf(stderr, "Error reading dataset '/UVBRates/CrossSections/hei_avg_crs' in %s.\n",
              my_chemistry->grackle_data_file);
      std::fprintf(stderr, "In order to use self-shielding, you must use the shielding datasets\n");
      return GR_FAIL;
    }
  }


  H5Fclose(file_id);


  // Get min/max of redshift vector
  my_rates->UVbackground_table.zmin = my_rates->UVbackground_table.z[0];
  my_rates->UVbackground_table.zmax = my_rates->UVbackground_table.z[Nz-1];

  // Print out some information about the dataset just read in.
  if (grackle_verbose) {
    std::fprintf(stdout, "UV background information:\n");
    std::fprintf(stdout, "  %s\n",info_string.data());
    std::fprintf(stdout, "  z_min = %6.3f\n  z_max = %6.3f\n",
            my_rates->UVbackground_table.zmin,
            my_rates->UVbackground_table.zmax);
  }

  // Set redshift on/off flags from data if not set.
  if (my_chemistry->UVbackground_redshift_on <= FLOAT_UNDEFINED) {
    my_chemistry->UVbackground_redshift_on =
      my_rates->UVbackground_table.zmax;
    if (grackle_verbose)
      std::fprintf(stdout, "Setting UVbackground_redshift_on to %f.\n",
              my_chemistry->UVbackground_redshift_on);
  }
  if (my_chemistry->UVbackground_redshift_fullon <= FLOAT_UNDEFINED) {
    my_chemistry->UVbackground_redshift_fullon =
      my_rates->UVbackground_table.zmax;
    if (grackle_verbose)
      std::fprintf(stdout, "Setting UVbackground_redshift_fullon to %f.\n",
              my_chemistry->UVbackground_redshift_fullon);
  }
  if (my_chemistry->UVbackground_redshift_drop <= FLOAT_UNDEFINED) {
    my_chemistry->UVbackground_redshift_drop =
      my_rates->UVbackground_table.zmin;
    if (grackle_verbose)
      std::fprintf(stdout, "Setting UVbackground_redshift_drop to %f.\n",
              my_chemistry->UVbackground_redshift_drop);
  }
  if (my_chemistry->UVbackground_redshift_off <= FLOAT_UNDEFINED) {
    my_chemistry->UVbackground_redshift_off =
      my_rates->UVbackground_table.zmin;
    if (grackle_verbose)
      std::fprintf(stdout, "Setting UVbackground_redshift_off to %f.\n",
              my_chemistry->UVbackground_redshift_off);
  }

  return GR_SUCCESS;
}

void free_UVBtable(UVBtable *table)
{
  // define a function that loosely approximates GRACKLE_FREE
  auto cleanup_fn = [](double*& ptr) {
    if (ptr != nullptr) {
      delete[] ptr;
      ptr = nullptr;
    }
  };

  cleanup_fn(table->z);
  cleanup_fn(table->k24);
  cleanup_fn(table->k25);
  cleanup_fn(table->k26);
  cleanup_fn(table->k27);
  cleanup_fn(table->k28);
  cleanup_fn(table->k29);
  cleanup_fn(table->k30);
  cleanup_fn(table->k31);
  cleanup_fn(table->kphCI);
  cleanup_fn(table->kphOI);
  cleanup_fn(table->kdissCO);
  cleanup_fn(table->kdissOH);
  cleanup_fn(table->kdissH2O);
  cleanup_fn(table->piHI);
  cleanup_fn(table->piHeII);
  cleanup_fn(table->piHeI);
  cleanup_fn(table->crsHI);
  cleanup_fn(table->crsHeII);
  cleanup_fn(table->crsHeI);
}

/// @brief specifies algorithm for looking up the `i`th pointer holding a
///     photo reaction rate from an instance of `chemistry_data_storage`.
///
/// This is intended to be registered with RegBuilder in order to provide
/// access to the various photo reaction rates.
///
/// @param my_rates The object from which the rate Entry is loaded
/// @param i the index of the queried rate
///
/// @todo
/// We should give some thought to either:
/// - generalizing this to also apply to uvbkg cooling rates
/// - or making a separate function for uvbkg cooling rates
///
/// @todo
/// We should also give thought to creating an analogous function for accessing
/// the rate tables
static ratequery::Entry get_PhotoRxn_Entry(chemistry_data_storage* my_rates,
                                           int i) {
  // NOTE: we have explicitly opted NOT to make use of ``offsetof`` to access
  // arbitrary values within a struct.
  // -> I'm VERY skeptical that valid C++ code can make use of ``offsetof`` for
  //    this fashion. In fact C++ provides the pointer-to-member machinery to
  //    try to accomplish this sort of thing
  // -> Long term, I think the robust thing to do is to start tracking the
  //    photo rxn rates in an array, rather than as members of a struct
  //    (this makes even more sense since we currently track the list of
  //    photo-rxn rates in 3 different kinds of structs)

  using ratequery::mk_invalid_Entry;
  using ratequery::new_Entry;

  if (my_rates == nullptr) {  // <- shouldn't come up
    return ratequery::mk_invalid_Entry();
  }
  switch (i) {
    case PhotoRxnLUT::k24:
      return new_Entry(&my_rates->k24, "k24");
    case PhotoRxnLUT::k25:
      return new_Entry(&my_rates->k25, "k25");
    case PhotoRxnLUT::k26:
      return new_Entry(&my_rates->k26, "k26");
    case PhotoRxnLUT::k27:
      return new_Entry(&my_rates->k27, "k27");
    case PhotoRxnLUT::k28:
      return new_Entry(&my_rates->k28, "k28");
    case PhotoRxnLUT::k29:
      return new_Entry(&my_rates->k29, "k29");
    case PhotoRxnLUT::k30:
      return new_Entry(&my_rates->k30, "k30");
    case PhotoRxnLUT::k31:
      return new_Entry(&my_rates->k31, "k31");
    case PhotoRxnLUT::kphCI:
      return new_Entry(&my_rates->kphCI_bg, "kphCI_bg");
    case PhotoRxnLUT::kphOI:
      return new_Entry(&my_rates->kphOI_bg, "kphOI_bg");
    case PhotoRxnLUT::kdissCO:
      return new_Entry(&my_rates->kdissCO_bg, "kdissCO_bg");
    case PhotoRxnLUT::kdissOH:
      return new_Entry(&my_rates->kdissOH_bg, "kdissOH_bg");
    case PhotoRxnLUT::kdissH2O:
      return new_Entry(&my_rates->kdissH2O_bg, "kdissH2O_bg");
    default: {
      return mk_invalid_Entry();
    }
  }
}

Expected<void, Error> add_UVbkg_recipies_to_RegBuilder(
    ratequery::RegBuilder& builder, const chemistry_data& my_chemistry) {
  if (my_chemistry.primordial_chemistry != 0) {
    if (builder.recipe_scalar(PhotoRxnLUT::NUM_ENTRIES, &get_PhotoRxn_Entry)
        != GR_SUCCESS) {
      return Unexpected(Error::msg_literal(
          "error in call to builder.recipe_scalar"));
    }
  }
  return Expected<void, Error>();
}

}  // namespace GRIMPL_NAMESPACE_DECL