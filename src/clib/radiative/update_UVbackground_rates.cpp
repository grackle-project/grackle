/***********************************************************************
/
/ Update UV background rates to current redshift
/
/
/ Copyright (c) 2013, Enzo/Grackle Development Team.
/
/ Distributed under the terms of the Enzo Public Licence.
/
/ The full license is in the file LICENSE, distributed with this 
/ software.
************************************************************************/

#include "./update_UVbackground_rates.hpp"
#include <cmath>
#include "grackle.h"
#include "internal_units.hpp"

namespace GRIMPL_NAMESPACE_DECL {

int update_UVbackground_rates(const chemistry_data *my_chemistry,
                              const chemistry_data_storage *my_rates,
                              PhotoRateStorage *my_uvb_rates,
                              const code_units *my_units)
{
  /* Return if there is no radiation (rates should be all zero). */

  if (my_chemistry->UVbackground == 0 ||
      my_chemistry->primordial_chemistry == 0)
    return GR_SUCCESS;

  /* Return if redshift is outside of on/off redshifts. */

  double Redshift = 1.0 / (my_units->a_value * my_units->a_units) - 1;
  if ( (Redshift < my_chemistry->UVbackground_redshift_off) ||
       (Redshift > my_chemistry->UVbackground_redshift_on) )
    return GR_SUCCESS;

  /* ------------------------------------------------------------------ */
  /* First, calculate the ramp value, a number between 0 and 1 which
     is used as an external control to the radiation. */

  double Ramp = 0;

  if (Redshift < my_chemistry->UVbackground_redshift_on && 
      Redshift >= my_chemistry->UVbackground_redshift_off) {

    if (Redshift > my_chemistry->UVbackground_redshift_fullon)
      Ramp = 0.5 - 0.5 * tanh(15.0 * (Redshift - 0.5 *
        (my_chemistry->UVbackground_redshift_on +
         my_chemistry->UVbackground_redshift_fullon)));
    else if (Redshift < my_chemistry->UVbackground_redshift_drop)
      Ramp = 0.5 - 0.5 * tanh(15.0 * (0.5 *
        (my_chemistry->UVbackground_redshift_drop +
         my_chemistry->UVbackground_redshift_off) - Redshift));
    else
      Ramp = 1.0;

  }


  /* Interpolate the UV background table. */
  
  // find interpolation index
  double *zvec = my_rates->UVbackground_table.z;
  double slope;
  int index=0;
  while (Redshift > zvec[index])
    index++;
  if(index == 0) index=1;
  if(index == my_rates->UVbackground_table.Nz) index--;
  double zvec_grad = std::log((1+zvec[index]) / (1+zvec[index-1]));
  double redshift_grad = std::log((1+Redshift) / (1+zvec[index-1]));
  // printf("index = %d, %.3f <= %.3f <= %.3f\n",index,zvec[index-1],Redshift,zvec[index]);

  double* out_photo_rxn_rates = my_uvb_rates->photo_rxn_rates;

  // *** k24 ***
  slope = std::log(my_rates->UVbackground_table.k24[index] /
              my_rates->UVbackground_table.k24[index-1]) / zvec_grad;
  out_photo_rxn_rates[PhotoRxnLUT::k24] = std::exp(redshift_grad * slope +
			  std::log(my_rates->UVbackground_table.k24[index-1]));

  // *** k25 ***
  slope = std::log(my_rates->UVbackground_table.k25[index] /
              my_rates->UVbackground_table.k25[index-1]) / zvec_grad;
  out_photo_rxn_rates[PhotoRxnLUT::k25] = std::exp(redshift_grad * slope +
			  std::log(my_rates->UVbackground_table.k25[index-1]));

  // *** k26 ***
  slope = std::log(my_rates->UVbackground_table.k26[index] /
              my_rates->UVbackground_table.k26[index-1]) / zvec_grad;
  out_photo_rxn_rates[PhotoRxnLUT::k26] = std::exp(redshift_grad * slope +
			  std::log(my_rates->UVbackground_table.k26[index-1]));

  if (my_chemistry->primordial_chemistry > 1) {

    // *** k27 ***
    slope = std::log(my_rates->UVbackground_table.k27[index] /
                my_rates->UVbackground_table.k27[index-1]) / zvec_grad;
    out_photo_rxn_rates[PhotoRxnLUT::k27] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.k27[index-1]));

    // *** k28 ***
    slope = std::log(my_rates->UVbackground_table.k28[index] /
                my_rates->UVbackground_table.k28[index-1]) / zvec_grad;
    out_photo_rxn_rates[PhotoRxnLUT::k28] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.k28[index-1]));

    // *** k29 ***
    slope = std::log(my_rates->UVbackground_table.k29[index] /
                my_rates->UVbackground_table.k29[index-1]) / zvec_grad;
    out_photo_rxn_rates[PhotoRxnLUT::k29] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.k29[index-1]));

    // *** k30 ***
    slope = std::log(my_rates->UVbackground_table.k30[index] /
                my_rates->UVbackground_table.k30[index-1]) / zvec_grad;
    out_photo_rxn_rates[PhotoRxnLUT::k30] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.k30[index-1]));

    // *** k31 ***
    slope = std::log(my_rates->UVbackground_table.k31[index] /
                my_rates->UVbackground_table.k31[index-1]) / zvec_grad;
    out_photo_rxn_rates[PhotoRxnLUT::k31] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.k31[index-1]));

  }

  if (my_chemistry->metal_chemistry > 0) {

    // The metal photo-ionization rates are zero when the corresponding
    // datasets are missing from the UV background table, so guard against
    // taking the log of zero.

    // *** kphCI ***
    if ((my_rates->UVbackground_table.kphCI[index-1] > 0.) &&
        (my_rates->UVbackground_table.kphCI[index] > 0.)) {
      slope = std::log(my_rates->UVbackground_table.kphCI[index] /
                  my_rates->UVbackground_table.kphCI[index-1]) / zvec_grad;
      out_photo_rxn_rates[PhotoRxnLUT::kphCI] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.kphCI[index-1]));
    } else {
      out_photo_rxn_rates[PhotoRxnLUT::kphCI] = 0.;
    }

    // *** kphOI ***
    if ((my_rates->UVbackground_table.kphOI[index-1] > 0.) &&
        (my_rates->UVbackground_table.kphOI[index] > 0.)) {
      slope = std::log(my_rates->UVbackground_table.kphOI[index] /
                  my_rates->UVbackground_table.kphOI[index-1]) / zvec_grad;
      out_photo_rxn_rates[PhotoRxnLUT::kphOI] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.kphOI[index-1]));
    } else {
      out_photo_rxn_rates[PhotoRxnLUT::kphOI] = 0.;
    }

    // *** kdissCO ***
    if ((my_rates->UVbackground_table.kdissCO[index-1] > 0.) &&
        (my_rates->UVbackground_table.kdissCO[index] > 0.)) {
      slope = std::log(my_rates->UVbackground_table.kdissCO[index] /
                  my_rates->UVbackground_table.kdissCO[index-1]) / zvec_grad;
      out_photo_rxn_rates[PhotoRxnLUT::kdissCO] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.kdissCO[index-1]));
    } else {
      out_photo_rxn_rates[PhotoRxnLUT::kdissCO] = 0.;
    }

    // *** kdissOH ***
    if ((my_rates->UVbackground_table.kdissOH[index-1] > 0.) &&
        (my_rates->UVbackground_table.kdissOH[index] > 0.)) {
      slope = std::log(my_rates->UVbackground_table.kdissOH[index] /
                  my_rates->UVbackground_table.kdissOH[index-1]) / zvec_grad;
      out_photo_rxn_rates[PhotoRxnLUT::kdissOH] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.kdissOH[index-1]));
    } else {
      out_photo_rxn_rates[PhotoRxnLUT::kdissOH] = 0.;
    }

    // *** kdissH2O ***
    if ((my_rates->UVbackground_table.kdissH2O[index-1] > 0.) &&
        (my_rates->UVbackground_table.kdissH2O[index] > 0.)) {
      slope = std::log(my_rates->UVbackground_table.kdissH2O[index] /
                  my_rates->UVbackground_table.kdissH2O[index-1]) / zvec_grad;
      out_photo_rxn_rates[PhotoRxnLUT::kdissH2O] = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.kdissH2O[index-1]));
    } else {
      out_photo_rxn_rates[PhotoRxnLUT::kdissH2O] = 0.;
    }

  }

  // *** piHI ***
  slope = std::log(my_rates->UVbackground_table.piHI[index] /
              my_rates->UVbackground_table.piHI[index-1]) / zvec_grad;
  my_uvb_rates->piHI = std::exp(redshift_grad * slope +
			   std::log(my_rates->UVbackground_table.piHI[index-1]));

  // *** piHeII ***
  slope = std::log(my_rates->UVbackground_table.piHeII[index] /
              my_rates->UVbackground_table.piHeII[index-1]) / zvec_grad;
  my_uvb_rates->piHeII = std::exp(redshift_grad * slope +
			     std::log(my_rates->UVbackground_table.piHeII[index-1]));

  // *** piHeI ***
  slope = std::log(my_rates->UVbackground_table.piHeI[index] /
              my_rates->UVbackground_table.piHeI[index-1]) / zvec_grad;
  my_uvb_rates->piHeI = std::exp(redshift_grad * slope +
			    std::log(my_rates->UVbackground_table.piHeI[index-1]));

  //
  // Cross sections are read from table in cgs, and remain in cgs.
  // Analytic self-shielding method assumes cross sections in cgs units
  //

  // *** crsHI ***
  if (my_chemistry->self_shielding_method > 0){
    slope = std::log(my_rates->UVbackground_table.crsHI[index] /
                my_rates->UVbackground_table.crsHI[index-1]) / zvec_grad;
    my_uvb_rates->crsHI = std::exp(redshift_grad * slope +
			      std::log(my_rates->UVbackground_table.crsHI[index-1]));

    // *** crsHeI ***
    slope = std::log(my_rates->UVbackground_table.crsHeI[index] /
                my_rates->UVbackground_table.crsHeI[index-1]) / zvec_grad;
    my_uvb_rates->crsHeI = std::exp(redshift_grad * slope +
			       std::log(my_rates->UVbackground_table.crsHeI[index-1]));

    // *** crsHeII ***
    slope = std::log(my_rates->UVbackground_table.crsHeII[index] /
                my_rates->UVbackground_table.crsHeII[index-1]) / zvec_grad;
    my_uvb_rates->crsHeII = std::exp(redshift_grad * slope +
				std::log(my_rates->UVbackground_table.crsHeII[index-1]));
  }

  // Now convert the rates to code units.

  InternalGrUnits internalu = new_internalu_legacy_C_(my_units);

  /* compared to Enzo source, there's an additional factor of
     1/ev2erg here, because the heating rates are stored as eV/s. */
  double CoolingUnits = internalu.coolunit / constants::ev2erg;

  out_photo_rxn_rates[PhotoRxnLUT::k24] *= my_units->time_units;
  out_photo_rxn_rates[PhotoRxnLUT::k25] *= my_units->time_units;
  out_photo_rxn_rates[PhotoRxnLUT::k26] *= my_units->time_units;
  
  if (my_chemistry->primordial_chemistry > 1) {
    out_photo_rxn_rates[PhotoRxnLUT::k27] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::k28] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::k29] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::k30] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::k31] *= my_units->time_units;
  }

  if (my_chemistry->metal_chemistry > 0) {
    out_photo_rxn_rates[PhotoRxnLUT::kphCI] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::kphOI] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::kdissCO] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::kdissOH] *= my_units->time_units;
    out_photo_rxn_rates[PhotoRxnLUT::kdissH2O] *= my_units->time_units;
  }
    
  my_uvb_rates->piHI /= CoolingUnits;
  my_uvb_rates->piHeII /= CoolingUnits;
  my_uvb_rates->piHeI /= CoolingUnits;

  // Now apply the Ramp factor
  out_photo_rxn_rates[PhotoRxnLUT::k24] *= Ramp;
  out_photo_rxn_rates[PhotoRxnLUT::k25] *= Ramp;
  out_photo_rxn_rates[PhotoRxnLUT::k26] *= Ramp;
  if (my_chemistry->primordial_chemistry > 1) {
    out_photo_rxn_rates[PhotoRxnLUT::k27] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::k28] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::k29] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::k30] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::k31] *= Ramp;
  }

  if (my_chemistry->metal_chemistry > 0) {
    out_photo_rxn_rates[PhotoRxnLUT::kphCI] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::kphOI] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::kdissCO] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::kdissOH] *= Ramp;
    out_photo_rxn_rates[PhotoRxnLUT::kdissH2O] *= Ramp;
  }
  my_uvb_rates->piHI *= Ramp;
  my_uvb_rates->piHeII *= Ramp;
  my_uvb_rates->piHeI *= Ramp;

  /* Molecular hydrogen constant photo-dissociation */

  /* Note that k31 can be set by above by the UV background table, in
     which case it is overwritten here if (LWbackground_intensity >
     0.0). */

  if (my_chemistry->LWbackground_intensity > 0.0) 
    out_photo_rxn_rates[PhotoRxnLUT::k31] = 1.38e-12 * my_chemistry->LWbackground_intensity *
      my_units->time_units;
  
  /* LWbackground_sawtooth_suppression is supposed to account for the
     suppression of LW flux due to Lyman-series absorption (giving a
     sawtooth pattern), a la Haiman & Abel, & Rees (2000).  This is
     really only applicable when there is plenty of neutral hydrogen
     is around, so I'm scaling it with Ramp: when Ramp==1 (fully
     re-ionized universe) there's no suppression. */

  if (my_chemistry->LWbackground_sawtooth_suppression) {
    double LymanSawtoothSuppressionFactor = 0.1 + 0.9 * Ramp;
  
    out_photo_rxn_rates[PhotoRxnLUT::k31] *= LymanSawtoothSuppressionFactor;
  }

  /* Compton X-ray heating */

  if (my_chemistry->Compton_xray_heating) {

    double RedshiftXrayCutoff = 5.0;

    /* This is sigma_thompson * c * (effective <h \nu>/<m_e c^2>) *
       U_xray * 1eV.  U_xray is the energy density of XRB in , <h \nu>
       is the average photon energy in keV, corrected for relativistic
       effects.  Eq.(4) and Eq.(11) of Madau & Efstathiou (1999) */
    
    my_uvb_rates->comp_xray = 4.15e-13 * 3.0e10 *
      (31.8*std::pow(1.0+Redshift, 0.3333)/511.0) * 
      (6.3e-5 * 1.6e-12) * 
      std::pow(1.0 + Redshift, 4.0) * 
      std::exp(-std::pow(Redshift/RedshiftXrayCutoff, 2.0)) / 
      CoolingUnits; 
  
    /* The effective temperature (in K).  Eq.(10) of Madau &
       Efstathiou (1999) with U_xray(z=0) = 6.3e-5 and U_cmb(z=0) =
       0.256 eV/cm3 */
    
    my_uvb_rates->temp_xray = 31.8e3*std::pow(1.0+Redshift, 0.3333)*1.6e-12/
      (4.0*1.38e-16) *
      6.3e-5 * std::pow(1.0 + Redshift, 4.0) * 
      std::exp(-std::pow(Redshift/RedshiftXrayCutoff, 2.0)) /
      (0.256 * (1+Redshift));  

  }

  return GR_SUCCESS;
}

}  // namespace GRIMPL_NAMESPACE_DECL