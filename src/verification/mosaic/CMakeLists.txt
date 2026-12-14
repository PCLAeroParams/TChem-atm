SET(MOSAIC_VALIDATION_DIR ${TCHEM_VERIFICATION_DIR}/mosaic)

SET(DRIVER_NAME "mosaic_driver")
add_executable(${DRIVER_NAME}.x
               ${DRIVER_NAME}.cpp
               update_thermodynamic_constants.cpp
               check_aerosol_mass.cpp
               adjust_liquid_aerosol.cpp
               compute_activities.cpp
               adjust_solid_aerosol.cpp
               do_full_deliquescence.cpp
               calculate_XT.cpp
               fnlog_gamZ.cpp
               fuchs_sutugin.cpp
               gas_diffusivity.cpp
               mean_molecular_speed.cpp
               fn_Keq.cpp
               drh_mutual.cpp
               fn_Po.cpp
               molality_0.cpp
               bin_molality.cpp
               bin_molality_60.cpp
               MTEM_compute_log_gamZ.cpp
               aerosol_water_up.cpp
               aerosol_water.cpp
               form_nahso4.cpp
               form_na2so4.cpp
               form_caco3.cpp
               form_cacl2.cpp
               form_cano3.cpp
               form_camsa2.cpp
               form_caso4.cpp
               form_nh4msa.cpp
               form_nh4so4.cpp
               form_nh4hso4.cpp
               form_nacl.cpp
               form_namsa.cpp
               form_nano3.cpp
               degas_nh3.cpp
               degas_hcl.cpp
               degas_hno3.cpp
               form_hcl.cpp
               form_hno3.cpp
               form_msa.cpp
               form_h2so4.cpp
               form_na2so4_nahso4.cpp
               form_lvcite_nh4hso4.cpp
               form_nh4so4_lvcite.cpp
               form_nh4no3.cpp
               form_nh4cl.cpp
               electrolytes_to_ions.cpp
               conform_electrolytes.cpp
               ions_to_electrolytes.cpp
               form_electrolytes.cpp
               quadratic.cpp
               absorb_tiny_nh4cl.cpp
               absorb_tiny_nh4no3.cpp
               degas_solid_nh4no3.cpp
               MESA_dissolve_small_salt.cpp
               MESA_estimate_eleliquid.cpp
               degas_solid_nh4cl.cpp
               aerosolmtc.cpp
               MESA.cpp
               MESA_PTC.cpp
               calc_dry_n_wet_aerosol_props.cpp
               MESA_convergence_criterion.cpp
               MESA_flux_salt.cpp
               aerosol_phase_state.cpp
               calculate_kelvin.cpp
               absorb_tiny_hcl.cpp
               absorb_tiny_hno3.cpp
               equilibrate_hcl.cpp
               equilibrate_hno3.cpp
               equilibrate_hcl_and_hno3.cpp
               equilibrate_acids.cpp
               ASTEM_flux_wet_case1.cpp
               ASTEM_flux_wet_case2.cpp
               ASTEM_flux_wet_case3.cpp
               ASTEM_flux_wet_case3a.cpp
               ASTEM_flux_wet_case3b.cpp
               ASTEM_flux_wet_case4.cpp
               ASTEM_flux_wet.cpp
               ASTEM_non_volatiles.cpp
               cubic.cpp
               ASTEM_flux_dry_case1.cpp
               ASTEM_flux_dry_case2.cpp
               ASTEM_flux_dry_case3a.cpp
               ASTEM_flux_dry_case3b.cpp
               ASTEM_flux_dry_case4.cpp
               ASTEM_flux_dry_case4a.cpp
               ASTEM_flux_dry_case4b.cpp
               ASTEM_flux_dry_case4ab.cpp
               ASTEM_flux_dry.cpp
               absorb_tiny_hcl.cpp
               absorb_tiny_hno3.cpp
               equilibrate_hcl.cpp
               equilibrate_hno3.cpp
               equilibrate_hcl_and_hno3.cpp
               equilibrate_acids.cpp
               ASTEM_flux_wet_case1.cpp
               ASTEM_flux_wet_case2.cpp
               ASTEM_flux_wet_case3.cpp
               ASTEM_flux_wet_case3a.cpp
               ASTEM_flux_wet_case3b.cpp
               ASTEM_flux_wet_case4.cpp
               ASTEM_flux_wet.cpp
               degas_tiny_nh4no3.cpp
               degas_tiny_nh4cl.cpp
               ASTEM_flux_mix_case4a.cpp
               ASTEM_flux_mix_case4b.cpp
               ASTEM_flux_mix.cpp
               ASTEM_flux_soa.cpp
               ASTEM_update_phase_eqblm.cpp
               ASTEM_calculate_dtmax.cpp
               ASTEM_semi_volatiles.cpp
               ASTEM_dtmax_soa.cpp
               ASTEM_secondary_organics.cpp
               ASTEM.cpp
               MOSAIC_dynamic_solver.cpp
               MOSAIC_BOX.cpp
)


TARGET_LINK_LIBRARIES(${DRIVER_NAME}.x verification;${TCHEM_ATM_LINK_LIBRARIES})


# list of test to run
SET(TEST_LIST
    update_thermodynamic_constants_input_ts_0
    check_aerosol_mass_input_ts_0
    adjust_liquid_aerosol_input_ts_0
    compute_activities_input_ts_0
    adjust_solid_aerosol_input_ts_0
    do_full_deliquescence_input_ts_0
    calculate_XT_input_ts_0
    fnlog_gamZ_input_ts_0
    fuchs_sutugin_input_ts_0
    gas_diffusivity_input_ts_0
    mean_molecular_speed_input_ts_0
    fn_Keq_input_ts_0
    drh_mutual_input_ts_0
    fn_Po_input_ts_0
    molality_0_input_ts_0
    bin_molality_input_ts_0
    bin_molality_60_input_ts_0
    MTEM_compute_log_gamZ_input_ts_0
    aerosol_water_up_input_ts_0
    aerosol_water_input_ts_0
    form_nahso4_input_ts_0
    form_na2so4_input_ts_0
    form_caco3_input_ts_0
    form_cacl2_input_ts_0
    form_cano3_input_ts_0
    form_camsa2_input_ts_0
    form_caso4_input_ts_0
    form_nh4msa_input_ts_0
    form_nh4so4_input_ts_0
    form_nh4hso4_input_ts_0
    form_nacl_input_ts_0
    form_namsa_input_ts_0
    form_nano3_input_ts_0
    degas_nh3_input_ts_0
    degas_hno3_input_ts_0
    degas_hcl_input_ts_0
    form_hcl_input_ts_0
    form_hno3_input_ts_0
    form_msa_input_ts_0
    form_h2so4_input_ts_0
    form_na2so4_nahso4_input_ts_0
    form_lvcite_nh4hso4_input_ts_0
    form_nh4so4_lvcite_input_ts_0
    form_nh4no3_input_ts_0
    form_nh4cl_input_ts_0
    electrolytes_to_ions_input_ts_0
    conform_electrolytes_input_ts_0
    ions_to_electrolytes_input_ts_0
    form_electrolytes_input_ts_0
    quadratic_input_ts_0
    absorb_tiny_nh4cl_input_ts_0
    absorb_tiny_nh4no3_input_ts_0
    degas_solid_nh4no3_input_ts_0
    MESA_dissolve_small_salt_input_ts_0
    MESA_estimate_eleliquid_input_ts_0
    degas_solid_nh4cl_input_ts_0
    aerosolmtc_input_ts_0
    MESA_input_ts_0
    MESA_PTC_input_ts_0
    calc_dry_n_wet_aerosol_props_input_ts_0
    MESA_convergence_criterion_input_ts_0
    MESA_flux_salt_input_ts_0
    aerosol_phase_state_input_ts_0
    calculate_kelvin_input_ts_0
    ASTEM_non_volatiles_input_ts_0
    cubic_input_ts_0
    ASTEM_flux_dry_case1_input_ts_0
    ASTEM_flux_dry_case2_input_ts_0
    ASTEM_flux_dry_case3a_input_ts_0
    ASTEM_flux_dry_case3b_input_ts_0
    ASTEM_flux_dry_case4_input_ts_0
    ASTEM_flux_dry_case4a_input_ts_0
    ASTEM_flux_dry_case4b_input_ts_0
    ASTEM_flux_dry_case4ab_input_ts_0
    ASTEM_flux_dry_input_ts_0
    absorb_tiny_hcl_input_ts_0
    absorb_tiny_hno3_input_ts_0
    equilibrate_hcl_input_ts_0
    equilibrate_hno3_input_ts_0
    equilibrate_hcl_and_hno3_input_ts_0
    equilibrate_acids_input_ts_0
    ASTEM_flux_wet_case1_input_ts_0
    ASTEM_flux_wet_case2_input_ts_0
    ASTEM_flux_wet_case3_input_ts_0
    ASTEM_flux_wet_case3a_input_ts_0
    ASTEM_flux_wet_case3b_input_ts_0
    ASTEM_flux_wet_case4_input_ts_0
    ASTEM_flux_wet_input_ts_0
    degas_tiny_nh4no3_input_ts_0
    degas_tiny_nh4cl_input_ts_0
    ASTEM_flux_mix_case4a_input_ts_0
    ASTEM_flux_mix_case4b_input_ts_0
    ASTEM_flux_mix_input_ts_0
    ASTEM_flux_soa_input_ts_0
    ASTEM_update_phase_eqblm_input_ts_0
    ASTEM_calculate_dtmax_input_ts_0
    form_electrolytes_no_sulfate_input_ts_0
    form_electrolytes_solid_phase_input_ts_0
    form_electrolytes_xt_one_input_ts_0
    conform_electrolytes_solid_phase_input_ts_0
    conform_electrolytes_xt_one_input_ts_0
    ASTEM_semi_volatiles_input_ts_0
    ASTEM_dtmax_soa_input_ts_0
    ASTEM_dtmax_soa_gas_side_input_ts_0
    ASTEM_secondary_organics_input_ts_0
    aerosol_phase_state_mixed_input_ts_0
    MESA_estimate_eleliquid_camsa2_input_ts_0
    ASTEM_non_volatiles_perturbed_input_ts_0
    ASTEM_input_ts_0
    ASTEM_perturbed_input_ts_0
    MOSAIC_dynamic_solver_input_ts_0
    MOSAIC_dynamic_solver_perturbed_input_ts_0
    MOSAIC_BOX_input_ts_0
    MOSAIC_BOX_perturbed_input_ts_0
    MOSAIC_BOX_dry_input_ts_0
    update_thermodynamic_constants_perturbed_input_ts_0
)

SET(TEST_BASELINE
    update_thermodynamic_constants_output_ts_0
    check_aerosol_mass_output_ts_0
    adjust_liquid_aerosol_output_ts_0
    compute_activities_output_ts_0
    adjust_solid_aerosol_output_ts_0
    do_full_deliquescence_output_ts_0
    calculate_XT_output_ts_0
    fnlog_gamZ_output_ts_0
    fuchs_sutugin_output_ts_0
    gas_diffusivity_output_ts_0
    mean_molecular_speed_output_ts_0
    fn_Keq_output_ts_0
    drh_mutual_output_ts_0
    fn_Po_output_ts_0
    molality_0_output_ts_0
    bin_molality_output_ts_0
    bin_molality_60_output_ts_0
    MTEM_compute_log_gamZ_output_ts_0
    aerosol_water_up_output_ts_0
    aerosol_water_output_ts_0
    form_nahso4_output_ts_0
    form_na2so4_output_ts_0
    form_caco3_output_ts_0
    form_cacl2_output_ts_0
    form_cano3_output_ts_0
    form_camsa2_output_ts_0
    form_caso4_output_ts_0
    form_nh4msa_output_ts_0
    form_nh4so4_output_ts_0
    form_nh4hso4_output_ts_0
    form_nacl_output_ts_0
    form_namsa_output_ts_0
    form_nano3_output_ts_0
    degas_nh3_output_ts_0
    degas_hno3_output_ts_0
    degas_hcl_output_ts_0
    form_hcl_output_ts_0
    form_hno3_output_ts_0
    form_msa_output_ts_0
    form_h2so4_output_ts_0
    form_na2so4_nahso4_output_ts_0
    form_lvcite_nh4hso4_output_ts_0
    form_nh4so4_lvcite_output_ts_0
    form_nh4no3_output_ts_0
    form_nh4cl_output_ts_0
    electrolytes_to_ions_output_ts_0
    conform_electrolytes_output_ts_0
    ions_to_electrolytes_output_ts_0
    form_electrolytes_output_ts_0
    quadratic_output_ts_0
    absorb_tiny_nh4cl_output_ts_0
    absorb_tiny_nh4no3_output_ts_0
    degas_solid_nh4no3_output_ts_0
    MESA_dissolve_small_salt_output_ts_0
    MESA_estimate_eleliquid_output_ts_0
    degas_solid_nh4cl_output_ts_0
    aerosolmtc_output_ts_0
    MESA_output_ts_0
    MESA_PTC_output_ts_0
    calc_dry_n_wet_aerosol_props_output_ts_0
    MESA_convergence_criterion_output_ts_0
    MESA_flux_salt_output_ts_0
    aerosol_phase_state_output_ts_0
    calculate_kelvin_output_ts_0
    ASTEM_non_volatiles_output_ts_0
    cubic_output_ts_0
    ASTEM_flux_dry_case1_output_ts_0
    ASTEM_flux_dry_case2_output_ts_0
    ASTEM_flux_dry_case3a_output_ts_0
    ASTEM_flux_dry_case3b_output_ts_0
    ASTEM_flux_dry_case4_output_ts_0
    ASTEM_flux_dry_case4a_output_ts_0
    ASTEM_flux_dry_case4b_output_ts_0
    ASTEM_flux_dry_case4ab_output_ts_0
    ASTEM_flux_dry_output_ts_0
    absorb_tiny_hcl_output_ts_0
    absorb_tiny_hno3_output_ts_0
    equilibrate_hcl_output_ts_0
    equilibrate_hno3_output_ts_0
    equilibrate_hcl_and_hno3_output_ts_0
    equilibrate_acids_output_ts_0
    ASTEM_flux_wet_case1_output_ts_0
    ASTEM_flux_wet_case2_output_ts_0
    ASTEM_flux_wet_case3_output_ts_0
    ASTEM_flux_wet_case3a_output_ts_0
    ASTEM_flux_wet_case3b_output_ts_0
    ASTEM_flux_wet_case4_output_ts_0
    ASTEM_flux_wet_output_ts_0
    degas_tiny_nh4no3_output_ts_0
    degas_tiny_nh4cl_output_ts_0
    ASTEM_flux_mix_case4a_output_ts_0
    ASTEM_flux_mix_case4b_output_ts_0
    ASTEM_flux_mix_output_ts_0
    ASTEM_flux_soa_output_ts_0
    ASTEM_update_phase_eqblm_output_ts_0
    ASTEM_calculate_dtmax_output_ts_0
    form_electrolytes_no_sulfate_output_ts_0
    form_electrolytes_solid_phase_output_ts_0
    form_electrolytes_xt_one_output_ts_0
    conform_electrolytes_solid_phase_output_ts_0
    conform_electrolytes_xt_one_output_ts_0
    ASTEM_semi_volatiles_output_ts_0
    ASTEM_dtmax_soa_output_ts_0
    ASTEM_dtmax_soa_gas_side_output_ts_0
    ASTEM_secondary_organics_output_ts_0
    aerosol_phase_state_mixed_output_ts_0
    MESA_estimate_eleliquid_camsa2_output_ts_0
    ASTEM_non_volatiles_perturbed_output_ts_0
    ASTEM_output_ts_0
    ASTEM_perturbed_output_ts_0
    MOSAIC_dynamic_solver_output_ts_0
    MOSAIC_dynamic_solver_perturbed_output_ts_0
    MOSAIC_BOX_output_ts_0
    MOSAIC_BOX_perturbed_output_ts_0
    MOSAIC_BOX_dry_output_ts_0
    update_thermodynamic_constants_perturbed_output_ts_0
)

SET(DEFAULT_TOL 1e-8)
set(ERROR_THRESHOLDS
    ${DEFAULT_TOL} # update_thermodynamic_constants_output_ts_0
    ${DEFAULT_TOL} # check_aerosol_mass_output_ts_0
    ${DEFAULT_TOL} # adjust_liquid_aerosol_output_ts_0
    ${DEFAULT_TOL} # compute_acivities_output_ts_0
    ${DEFAULT_TOL} # adjust_solid_aerosol_output_ts_0
    ${DEFAULT_TOL} # do_full_deliquescence_output_ts_0
    ${DEFAULT_TOL} # calculate_XT_output_ts_0
    ${DEFAULT_TOL} # fnlog_gamZ_output_ts_0
    ${DEFAULT_TOL} # fuchs_sutugin_output_ts_0
    ${DEFAULT_TOL} # gas_diffusivity_output_ts_0
    ${DEFAULT_TOL} # mean_molecular_speed_output_ts_0
    ${DEFAULT_TOL} # fn_Keq_output_ts_0
    ${DEFAULT_TOL} # drh_mutual_output_ts_0
    1e-9 # fn_Po_output_ts_0 (Po is about 2, so this catches a relative error of 1e-9)
    ${DEFAULT_TOL} # molality_0_output_ts_0
    ${DEFAULT_TOL} # bin_molality_output_ts_0
    ${DEFAULT_TOL} # bin_molality_60_output_ts_0
    ${DEFAULT_TOL} # MTEM_compute_log_gamZ_output_ts_0
    ${DEFAULT_TOL} # aerosol_water_up_output_ts_0
    ${DEFAULT_TOL} # aerosol_water_output_ts_0
    ${DEFAULT_TOL} # form_nahso4_output_ts_0
    ${DEFAULT_TOL} # form_na2so4_output_ts_0
    ${DEFAULT_TOL} # form_caco3_output_ts_0
    ${DEFAULT_TOL} # form_cacl2_output_ts_0
    ${DEFAULT_TOL} # form_cano3_output_ts_0
    ${DEFAULT_TOL} # form_camsa2_output_ts_0
    ${DEFAULT_TOL} # form_caso4_output_ts_0
    ${DEFAULT_TOL} # form_nh4msa_output_ts_0
    ${DEFAULT_TOL} # form_nh4so4_output_ts_0
    ${DEFAULT_TOL} # form_nh4hso4_output_ts_0
    ${DEFAULT_TOL} # form_nacl_output_ts_0
    ${DEFAULT_TOL} # form_namsa_output_ts_0
    ${DEFAULT_TOL} # form_nano3_output_ts_0
    ${DEFAULT_TOL} # degas_nh3_output_ts_0
    ${DEFAULT_TOL} # degas_hno3_output_ts_0
    ${DEFAULT_TOL} # degas_hcl_output_ts_0
    ${DEFAULT_TOL} # form_hcl_output_ts_0
    ${DEFAULT_TOL} # form_hno3_output_ts_0
    ${DEFAULT_TOL} # form_msa_output_ts_0
    ${DEFAULT_TOL} # form_h2so4_output_ts_0
    ${DEFAULT_TOL} # form_na2so4_nahso4_output_ts_0
    ${DEFAULT_TOL} # form_lvcite_nh4hso4_output_ts_0
    ${DEFAULT_TOL} # form_nh4so4_lvcite_output_ts_0
    ${DEFAULT_TOL} # form_nh4no3_output_ts_0
    ${DEFAULT_TOL} # form_nh4cl_output_ts_0
    ${DEFAULT_TOL} # electrolytes_to_ions_output_ts_0
    ${DEFAULT_TOL} # conform_electrolytes_output_ts_0
    ${DEFAULT_TOL} # ions_to_electrolytes_output_ts_0
    ${DEFAULT_TOL} # form_electrolytes_output_ts_0
    ${DEFAULT_TOL} # quadratic_output_ts_0
    ${DEFAULT_TOL} # absorb_tiny_nh4cl_output_ts_0
    ${DEFAULT_TOL} # absorb_tiny_nh4no3_output_ts_0
    ${DEFAULT_TOL} # degas_solid_nh4no3_output_ts_0
    ${DEFAULT_TOL} # MESA_dissolve_small_salt_output_ts_0
    ${DEFAULT_TOL} # MESA_estimate_eleliquid_output_ts_0
    ${DEFAULT_TOL} # degas_solid_nh4cl_output_ts_0
    ${DEFAULT_TOL} # aerosolmtc_output_ts_0
    ${DEFAULT_TOL} # MESA_output_ts_0
    ${DEFAULT_TOL} # MESA_PTC_output_ts_0
    ${DEFAULT_TOL} # calc_dry_n_wet_aerosol_props_output_ts_0
    ${DEFAULT_TOL} # MESA_convergence_criterion_output_ts_0
    ${DEFAULT_TOL} # MESA_flux_salt_output_ts_0
    ${DEFAULT_TOL} # aerosol_phase_state_output_ts_0
    ${DEFAULT_TOL} # calculate_kelvin_output_ts_0
    1e-7 # ASTEM_non_volatiles_output_ts_0
    ${DEFAULT_TOL} # cubic_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case1_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case2_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case3a_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case3b_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case4_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case4a_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case4b_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_case4ab_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_dry_output_ts_0
    ${DEFAULT_TOL} # absorb_tiny_hcl_output_ts_0
    ${DEFAULT_TOL} # absorb_tiny_hno3_output_ts_0
    ${DEFAULT_TOL} # equilibrate_hcl_output_ts_0
    ${DEFAULT_TOL} # equilibrate_hno3_output_ts_0
    ${DEFAULT_TOL} # equilibrate_hcl_and_hno3_output_ts_0
    ${DEFAULT_TOL} # equilibrate_acids_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_case1_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_case2_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_case3_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_case3a_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_case3b_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_case4_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_wet_output_ts_0
    ${DEFAULT_TOL} # degas_tiny_nh4no3_output_ts_0
    ${DEFAULT_TOL} # degas_tiny_nh4cl_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_mix_case4a_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_mix_case4b_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_mix_output_ts_0
    ${DEFAULT_TOL} # ASTEM_flux_soa_output_ts_0
    ${DEFAULT_TOL} # ASTEM_update_phase_eqblm_output_ts_0
    ${DEFAULT_TOL} # ASTEM_calculate_dtmax_output_ts_0
    ${DEFAULT_TOL} # form_electrolytes_no_sulfate_output_ts_0
    ${DEFAULT_TOL} # form_electrolytes_solid_phase_output_ts_0
    ${DEFAULT_TOL} # form_electrolytes_xt_one_output_ts_0
    ${DEFAULT_TOL} # conform_electrolytes_solid_phase_output_ts_0
    ${DEFAULT_TOL} # conform_electrolytes_xt_one_output_ts_0
    ${DEFAULT_TOL} # ASTEM_semi_volatiles_output_ts_0
    ${DEFAULT_TOL} # ASTEM_dtmax_soa_output_ts_0
    ${DEFAULT_TOL} # ASTEM_dtmax_soa_gas_side_output_ts_0
    ${DEFAULT_TOL} # ASTEM_secondary_organics_output_ts_0
    ${DEFAULT_TOL} # aerosol_phase_state_mixed_output_ts_0
    ${DEFAULT_TOL} # MESA_estimate_eleliquid_camsa2_output_ts_0
    ${DEFAULT_TOL} # ASTEM_non_volatiles_perturbed_output_ts_0
    1e-7 # ASTEM_output_ts_0 
    ${DEFAULT_TOL} # ASTEM_perturbed_output_ts_0
    1e-7 # MOSAIC_dynamic_solver_output_ts_0 
    ${DEFAULT_TOL} # MOSAIC_dynamic_solver_perturbed_output_ts_0
    1e-7 # MOSAIC_BOX_output_ts_0
    1e-7 # MOSAIC_BOX_perturbed_output_ts_0
    ${DEFAULT_TOL} # MOSAIC_BOX_dry_output_ts_0
    ${DEFAULT_TOL} # update_thermodynamic_constants_perturbed_output_ts_0
)

foreach(input tol baseline IN ZIP_LISTS TEST_LIST ERROR_THRESHOLDS TEST_BASELINE)
  # add a test to run the skywalker driver
  ADD_TEST(run_${input} ${DRIVER_NAME}.x ${MOSAIC_VALIDATION_DIR}/${input}.yaml)

  # copy the baseline file into place.
   configure_file(
     ${MOSAIC_VALIDATION_DIR}/${baseline}.py
     ${CMAKE_CURRENT_BINARY_DIR}/${input}.py
     COPYONLY
   )
  # add a test to validate TChem-atm's results against the baseline.
  ADD_TEST(validate_${input} python3 ${TCHEM_VERIFICATION_DIR}/file_difference_checker.py
            TChem_${input}.py ${input}.py
            True 
            ${tol}
            )

  # The validation reads the run's output: run it only after the run succeeds
  SET_TESTS_PROPERTIES(run_${input} PROPERTIES FIXTURES_SETUP run_${input})
  SET_TESTS_PROPERTIES(validate_${input} PROPERTIES FIXTURES_REQUIRED run_${input})

endforeach()
