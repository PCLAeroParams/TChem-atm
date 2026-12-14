/* =====================================================================================
TChem-atm version 2.0.0
Copyright (2025) NTESS
https://github.com/sandialabs/TChem-atm

Copyright 2025 National Technology & Engineering Solutions of Sandia, LLC
(NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
Government retains certain rights in this software.

This file is part of TChem-atm. TChem-atm is open source software: you can redistribute
it and/or modify it under the terms of BSD 2-Clause License
(https://opensource.org/licenses/BSD-2-Clause). A copy of the licese is also
provided under the main directory

Questions? Contact Oscar Diaz-Ibarra at <odiazib@sandia.gov>, or
           Cosmin Safta at <csafta@sandia.gov> or,
           Nicole Riemer at <nriemer@illinois.edu> or,
           Matthew West at <mwest@illinois.edu>

Sandia National Laboratories, New Mexico/Livermore, NM/CA, USA
=====================================================================================
*/
#include <iostream>
#include <verification.hpp>

#if defined(TCHEM_ATM_ENABLE_SKYWALKER)
 #include "skywalker.hpp"
 using namespace skywalker;
 using namespace TChem;
#endif
void usage() {
  std::cerr << "mosaic_driver: a Skywalker driver for validating the "
               "mosaic routines."
            << std::endl;
  std::cerr << "mosaic_driver: usage:" << std::endl;
  std::cerr << "mosaic_driver <input.yaml>" << std::endl;
  exit(0);
}

void update_thermodynamic_constants(Ensemble *ensemble);

void check_aerosol_mass(Ensemble *ensemble);

void adjust_liquid_aerosol(Ensemble *ensemble);

void compute_activities(Ensemble *ensemble);

void adjust_solid_aerosol(Ensemble *ensemble);

void do_full_deliquescence(Ensemble *ensemble);

void calculate_XT(Ensemble *ensemble);

void fnlog_gamZ(Ensemble *ensemble);

void fuchs_sutugin(Ensemble *ensemble);

void gas_diffusivity(Ensemble *ensemble);

void mean_molecular_speed(Ensemble *ensemble);

void fn_Keq(Ensemble *ensemble);

void drh_mutual(Ensemble *ensemble);

void fn_Po(Ensemble *ensemble);

void molality_0(Ensemble *ensemble);

void bin_molality(Ensemble *ensemble);

void bin_molality_60(Ensemble *ensemble);

void MTEM_compute_log_gamZ(Ensemble *ensemble);

void aerosol_water_up(Ensemble *ensemble);

void aerosol_water(Ensemble *ensemble);

void form_nahso4(Ensemble *ensemble);

void form_na2so4(Ensemble *ensemble);

void form_caco3(Ensemble *ensemble);

void form_cacl2(Ensemble *ensemble);

void form_cano3(Ensemble *ensemble);

void form_camsa2(Ensemble *ensemble);

void form_caso4(Ensemble *ensemble);

void form_nh4msa(Ensemble *ensemble);

void form_nh4so4(Ensemble *ensemble);

void form_nh4hso4(Ensemble *ensemble);

void form_nacl(Ensemble *ensemble);

void form_namsa(Ensemble *ensemble);

void form_nano3(Ensemble *ensemble);

void degas_nh3(Ensemble *ensemble);

void degas_hcl(Ensemble *ensemble);

void degas_hno3(Ensemble *ensemble);

void form_hcl(Ensemble *ensemble);

void form_hno3(Ensemble *ensemble);

void form_msa(Ensemble *ensemble);

void form_h2so4(Ensemble *ensemble);

void form_na2so4_nahso4(Ensemble *ensemble);

void form_lvcite_nh4hso4(Ensemble *ensemble);

void form_nh4so4_lvcite(Ensemble *ensemble);

void form_nh4no3(Ensemble *ensemble);

void form_nh4cl(Ensemble *ensemble);

void electrolytes_to_ions(Ensemble *ensemble);

void conform_electrolytes(Ensemble *ensemble);

void ions_to_electrolytes(Ensemble *ensemble);

void form_electrolytes(Ensemble *ensemble);

void quadratic(Ensemble *ensemble);

void absorb_tiny_nh4cl(Ensemble *ensemble);

void absorb_tiny_nh4no3(Ensemble *ensemble);

void degas_solid_nh4no3(Ensemble *ensemble);

void MESA_dissolve_small_salt(Ensemble *ensemble);

void MESA_estimate_eleliquid(Ensemble *ensemble);

void degas_solid_nh4cl(Ensemble *ensemble);

void aerosolmtc(Ensemble *ensemble);

void MESA(Ensemble *ensemble);

void MESA_PTC(Ensemble *ensemble);

void calc_dry_n_wet_aerosol_props(Ensemble *ensemble);

void MESA_convergence_criterion(Ensemble *ensemble);

void MESA_flux_salt(Ensemble *ensemble);

void aerosol_phase_state(Ensemble *ensemble);

void calculate_kelvin(Ensemble *ensemble);

void ASTEM_non_volatiles(Ensemble *ensemble);

void cubic(Ensemble *ensemble);

void ASTEM_flux_dry_case1(Ensemble *ensemble);

void ASTEM_flux_dry_case2(Ensemble *ensemble);

void ASTEM_flux_dry_case3a(Ensemble *ensemble);

void ASTEM_flux_dry_case3b(Ensemble *ensemble);

void ASTEM_flux_dry_case4(Ensemble *ensemble);

void ASTEM_flux_dry_case4a(Ensemble *ensemble);

void ASTEM_flux_dry_case4b(Ensemble *ensemble);

void ASTEM_flux_dry_case4ab(Ensemble *ensemble);

void ASTEM_flux_dry(Ensemble *ensemble);

void absorb_tiny_hcl(Ensemble *ensemble);

void absorb_tiny_hno3(Ensemble *ensemble);

void equilibrate_hcl(Ensemble *ensemble);

void equilibrate_hno3(Ensemble *ensemble);

void equilibrate_hcl_and_hno3(Ensemble *ensemble);

void equilibrate_acids(Ensemble *ensemble);

void ASTEM_flux_wet_case1(Ensemble *ensemble);

void ASTEM_flux_wet_case2(Ensemble *ensemble);

void ASTEM_flux_wet_case3(Ensemble *ensemble);

void ASTEM_flux_wet_case3a(Ensemble *ensemble);

void ASTEM_flux_wet_case3b(Ensemble *ensemble);

void ASTEM_flux_wet_case4(Ensemble *ensemble);

void ASTEM_flux_wet(Ensemble *ensemble);

void degas_tiny_nh4no3(Ensemble *ensemble);

void degas_tiny_nh4cl(Ensemble *ensemble);

void ASTEM_flux_mix_case4a(Ensemble *ensemble);

void ASTEM_flux_mix_case4b(Ensemble *ensemble);

void ASTEM_flux_mix(Ensemble *ensemble);

void ASTEM_flux_soa(Ensemble *ensemble);

void ASTEM_update_phase_eqblm(Ensemble *ensemble);

void ASTEM_calculate_dtmax(Ensemble *ensemble);

void ASTEM_semi_volatiles(Ensemble *ensemble);

void ASTEM_dtmax_soa(Ensemble *ensemble);

void ASTEM_secondary_organics(Ensemble *ensemble);

void ASTEM(Ensemble *ensemble);

void MOSAIC_dynamic_solver(Ensemble *ensemble);

void MOSAIC_BOX(Ensemble *ensemble);

int main(int argc, char **argv) {
  if (argc == 1) {
    usage();
  }

  verification::initialize(argc, argv);
  std::string input_file = argv[1];
  std::string output_file = verification::output_name(input_file);
  std::cout << argv[0] << ": reading " << input_file << std::endl;

  // Load the ensemble. Any error encountered is fatal.
  Ensemble *ensemble = skywalker::load_ensemble(input_file, "TChem-atm");

  // the settings.
  Settings settings = ensemble->settings();
  if (!settings.has("function")) {
    std::cerr << "No function specified in TChem-atm.settings!" << std::endl;
    exit(1);
  }

  // Dispatch to the requested function.
  auto func_name = settings.get("function");
  try {
    if (func_name == "update_thermodynamic_constants") {
      update_thermodynamic_constants(ensemble);
    } else if (func_name == "check_aerosol_mass") {
      check_aerosol_mass(ensemble);
    } else if (func_name == "adjust_liquid_aerosol") {
      adjust_liquid_aerosol(ensemble);
    } else if (func_name == "compute_activities") {
      compute_activities(ensemble);
    } else if (func_name == "adjust_solid_aerosol") {
      adjust_solid_aerosol(ensemble);
    } else if (func_name == "do_full_deliquescence") {
      do_full_deliquescence(ensemble);
    } else if (func_name == "calculate_XT") {
      calculate_XT(ensemble);
    } else if (func_name == "fnlog_gamZ") {
      fnlog_gamZ(ensemble);
    } else if (func_name == "fuchs_sutugin") {
      fuchs_sutugin(ensemble);
    } else if (func_name == "gas_diffusivity") {
      gas_diffusivity(ensemble);
    } else if (func_name == "mean_molecular_speed") {
      mean_molecular_speed(ensemble);
    } else if (func_name == "fn_Keq") {
      fn_Keq(ensemble);
    } else if (func_name == "drh_mutual") {
      drh_mutual(ensemble);
    } else if (func_name == "fn_Po") {
      fn_Po(ensemble);
    } else if (func_name == "molality_0") {
      molality_0(ensemble);
    } else if (func_name == "bin_molality") {
      bin_molality(ensemble);
    } else if (func_name == "bin_molality_60") {
      bin_molality_60(ensemble);
    } else if (func_name == "MTEM_compute_log_gamZ") {
      MTEM_compute_log_gamZ(ensemble);
    } else if (func_name == "aerosol_water_up") {
      aerosol_water_up(ensemble);
    } else if (func_name == "aerosol_water") {
      aerosol_water(ensemble);
    } else if (func_name == "form_nahso4") {
      form_nahso4(ensemble);
    } else if (func_name == "form_na2so4") {
      form_na2so4(ensemble);
    } else if (func_name == "form_caco3") {
      form_caco3(ensemble);
    } else if (func_name == "form_cacl2") {
      form_cacl2(ensemble);
    } else if (func_name == "form_cano3") {
      form_cano3(ensemble);
    } else if (func_name == "form_camsa2") {
      form_camsa2(ensemble);
    } else if (func_name == "form_caso4") {
      form_caso4(ensemble);
    } else if (func_name == "form_nh4msa") {
      form_nh4msa(ensemble);
    } else if (func_name == "form_nh4so4") {
      form_nh4so4(ensemble);
    } else if (func_name == "form_nh4hso4") {
      form_nh4hso4(ensemble);
    } else if (func_name == "form_nacl") {
      form_nacl(ensemble);
    } else if (func_name == "form_namsa") {
      form_namsa(ensemble);
    } else if (func_name == "form_nano3") {
      form_nano3(ensemble);
    } else if (func_name == "degas_nh3") {
      degas_nh3(ensemble);
    } else if (func_name == "degas_hcl") {
      degas_hcl(ensemble);
    } else if (func_name == "degas_hno3") {
      degas_hno3(ensemble);
    } else if (func_name == "form_hcl") {
      form_hcl(ensemble);
    } else if (func_name == "form_hno3") {
      form_hno3(ensemble);
    } else if (func_name == "form_msa") {
      form_msa(ensemble);
    } else if (func_name == "form_h2so4") {
      form_h2so4(ensemble);
    } else if (func_name == "form_na2so4_nahso4") {
      form_na2so4_nahso4(ensemble);
    } else if (func_name == "form_lvcite_nh4hso4") {
      form_lvcite_nh4hso4(ensemble);
    } else if (func_name == "form_nh4so4_lvcite") {
      form_nh4so4_lvcite(ensemble);
    } else if (func_name == "form_nh4no3") {
      form_nh4no3(ensemble);
    } else if (func_name == "form_nh4cl") {
      form_nh4cl(ensemble);
    } else if (func_name == "electrolytes_to_ions") {
      electrolytes_to_ions(ensemble);
    } else if (func_name == "conform_electrolytes") {
      conform_electrolytes(ensemble);
    } else if (func_name == "ions_to_electrolytes") {
      ions_to_electrolytes(ensemble);
    } else if (func_name == "form_electrolytes") {
      form_electrolytes(ensemble);
    } else if (func_name == "quadratic") {
      quadratic(ensemble);
    } else if (func_name == "absorb_tiny_nh4cl") {
      absorb_tiny_nh4cl(ensemble);
    } else if (func_name == "absorb_tiny_nh4no3") {
      absorb_tiny_nh4no3(ensemble);
    } else if (func_name == "degas_solid_nh4no3") {
      degas_solid_nh4no3(ensemble);
    } else if (func_name == "MESA_dissolve_small_salt") {
      MESA_dissolve_small_salt(ensemble);
    } else if (func_name == "MESA_estimate_eleliquid") {
      MESA_estimate_eleliquid(ensemble);
    } else if (func_name == "degas_solid_nh4cl") {
      degas_solid_nh4cl(ensemble);
    } else if (func_name == "aerosol_mtc") {
      aerosolmtc(ensemble);
    } else if (func_name == "MESA") {
      MESA(ensemble);
    } else if (func_name == "MESA_PTC") {
      MESA_PTC(ensemble);
    } else if (func_name == "calc_dry_n_wet_aerosol_props") {
      calc_dry_n_wet_aerosol_props(ensemble);
    } else if (func_name == "MESA_convergence_criterion") {
      MESA_convergence_criterion(ensemble);
    } else if (func_name == "MESA_flux_salt") {
      MESA_flux_salt(ensemble);
    } else if (func_name == "aerosol_phase_state") {
      aerosol_phase_state(ensemble);
    } else if (func_name == "calculate_kelvin") {
      calculate_kelvin(ensemble);
    } else if (func_name == "ASTEM_non_volatiles") {
      ASTEM_non_volatiles(ensemble);
    } else if (func_name == "aerosolmtc") {
      aerosolmtc(ensemble);
    } else if (func_name == "cubic") {
      cubic(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case1") {
      ASTEM_flux_dry_case1(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case2") {
      ASTEM_flux_dry_case2(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case3a") {
      ASTEM_flux_dry_case3a(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case3b") {
      ASTEM_flux_dry_case3b(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case4") {
      ASTEM_flux_dry_case4(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case4a") {
      ASTEM_flux_dry_case4a(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case4b") {
      ASTEM_flux_dry_case4b(ensemble);
    } else if (func_name == "ASTEM_flux_dry_case4ab") {
      ASTEM_flux_dry_case4ab(ensemble);
    } else if (func_name == "ASTEM_flux_dry") {
      ASTEM_flux_dry(ensemble);
    } else if (func_name == "absorb_tiny_hcl") {
      absorb_tiny_hcl(ensemble);
    } else if (func_name == "absorb_tiny_hno3") {
      absorb_tiny_hno3(ensemble);
    } else if (func_name == "equilibrate_hcl") {
      equilibrate_hcl(ensemble);
    } else if (func_name == "equilibrate_hno3") {
      equilibrate_hno3(ensemble);
    } else if (func_name == "equilibrate_hcl_and_hno3") {
      equilibrate_hcl_and_hno3(ensemble);
    } else if (func_name == "equilibrate_acids") {
      equilibrate_acids(ensemble);
    } else if (func_name == "ASTEM_flux_wet_case1") {
      ASTEM_flux_wet_case1(ensemble);
    } else if (func_name == "ASTEM_flux_wet_case2") {
      ASTEM_flux_wet_case2(ensemble);
    } else if (func_name == "ASTEM_flux_wet_case3") {
      ASTEM_flux_wet_case3(ensemble);
    } else if (func_name == "ASTEM_flux_wet_case3a") {
      ASTEM_flux_wet_case3a(ensemble);
    } else if (func_name == "ASTEM_flux_wet_case3b") {
      ASTEM_flux_wet_case3b(ensemble);
    } else if (func_name == "ASTEM_flux_wet_case4") {
      ASTEM_flux_wet_case4(ensemble);
    } else if (func_name == "ASTEM_flux_wet") {
      ASTEM_flux_wet(ensemble);
    } else if (func_name == "degas_tiny_nh4no3") {
      degas_tiny_nh4no3(ensemble);
    } else if (func_name == "degas_tiny_nh4cl") {
      degas_tiny_nh4cl(ensemble);
    } else if (func_name == "ASTEM_flux_mix_case4a") {
      ASTEM_flux_mix_case4a(ensemble);
    } else if (func_name == "ASTEM_flux_mix_case4b") {
      ASTEM_flux_mix_case4b(ensemble);
    } else if (func_name == "ASTEM_flux_mix") {
      ASTEM_flux_mix(ensemble);
    } else if (func_name == "ASTEM_flux_soa") {
      ASTEM_flux_soa(ensemble);
    } else if (func_name == "ASTEM_update_phase_eqblm") {
      ASTEM_update_phase_eqblm(ensemble);
    } else if (func_name == "ASTEM_calculate_dtmax") {
      ASTEM_calculate_dtmax(ensemble);
    } else if (func_name == "ASTEM_semi_volatiles") {
      ASTEM_semi_volatiles(ensemble);
    } else if (func_name == "ASTEM_dtmax_soa") {
      ASTEM_dtmax_soa(ensemble);
    } else if (func_name == "ASTEM_secondary_organics") {
      ASTEM_secondary_organics(ensemble);
    } else if (func_name == "ASTEM") {
      ASTEM(ensemble);
    } else if (func_name == "MOSAIC_dynamic_solver") {
      MOSAIC_dynamic_solver(ensemble);
    } else if (func_name == "MOSAIC_BOX") {
      MOSAIC_BOX(ensemble);
    } else {
      std::cerr << "Error: Function name '" << func_name
                << "' does not have an implemented test!" << std::endl;
      exit(1);
    }
  } catch (std::exception &e) {
    std::cerr << argv[0] << ": Error: " << e.what() << std::endl;
  }

  // Write out a Python module.
  std::cout << argv[0] << ": writing " << output_file << std::endl;
  ensemble->write(output_file);

  // Clean up.
  delete ensemble;
  verification::finalize();
}
