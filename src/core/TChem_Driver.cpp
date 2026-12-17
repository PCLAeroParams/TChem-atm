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
#include <cstdio>
#include <cstdlib>
#include "TChem_Driver.hpp"
#include "TChem.hpp"
#include "TChem_KineticModelNCAR_ConstData.hpp"
#include "TChem_CommandLineParser.hpp"
#include "TChem_Impl_MultiphaseRHSFunctor.hpp" // includes RHS types
#include "TChem_AerosolChemistry_CVODE_K_BatchedGMRES.hpp" // SUNLinearSolverContent_BatchedGMRES

using real_type = TChem::real_type;
using ordinal_type = TChem::ordinal_type;

using exec_space = Kokkos::DefaultExecutionSpace;
using host_exec_space = Kokkos::DefaultHostExecutionSpace;

using host_device_type = typename Tines::UseThisDevice<TChem::host_exec_space>::type;
using device_type = typename Tines::UseThisDevice<exec_space>::type;

static TChem::Driver *g_tchem = nullptr;

static int check_flag(const int flag, const std::string funcname)
{
  if (flag < 0) {
    std::cerr << "ERROR: " << funcname << " returned " << flag << std::endl;
    return 1;
  }
  return 0;
}
/**
 * Output statistics from CVODE solver.
 */
void print_cvode_statistics(void* cvode_mem) {
  long int nst, nfe, nsetups, nje, nni, ncfn, netf, nfeLS, nli;
  int retval;

  retval = CVodeGetNumSteps(cvode_mem, &nst);
  check_flag(retval, "CVodeGetNumSteps");

  retval = CVodeGetNumRhsEvals(cvode_mem, &nfe);
  check_flag(retval, "CVodeGetNumRhsEvals");

  retval = CVodeGetNumLinSolvSetups(cvode_mem, &nsetups);
  check_flag(retval, "CVodeGetNumLinSolvSetups");

  retval = CVodeGetNumErrTestFails(cvode_mem, &netf);
  check_flag(retval, "CVodeGetNumErrTestFails");

  retval = CVodeGetNumNonlinSolvIters(cvode_mem, &nni);
  check_flag(retval, "CVodeGetNumNonlinSolvIters");

  retval = CVodeGetNumNonlinSolvConvFails(cvode_mem, &ncfn);
  check_flag(retval, "CVodeGetNumNonlinSolvConvFails");

  retval = CVodeGetNumJacEvals(cvode_mem, &nje);
  check_flag(retval, "CVodeGetNumJacEvals");

  retval = CVodeGetNumLinRhsEvals(cvode_mem, &nfeLS);
  check_flag(retval, "CVodeGetNumLinRhsEvals");

  retval = CVodeGetNumLinIters(cvode_mem, &nli);
  check_flag(retval, "CVodeGetNumLinIters");

  std::cout << "\nFinal Statistics:\n"
            << "  Steps            = " << nst << "\n"
            << "  RHS evals        = " << nfe << "\n"
            << "  LS RHS evals     = " << nfeLS << "\n"
            << "  Total RHS evals  = " << (nfe + nfeLS) << "\n"
            << "  LS setups        = " << nsetups << "\n"
            << "  LS iters (GMRES) = " << nli << "\n"
            << "  Jac evals        = " << nje << "\n"
            << "  NLS iters        = " << nni << "\n"
            << "  NLS fails        = " << ncfn << "\n"
            << "  Error test fails = " << netf << "\n";
}

/**
 * Initialize the TChem model given input YAML files.
 */
void initialize(const char* chemFile, const char* aeroFile, const char* numericsFile,
  const ordinal_type nBatch){

  g_tchem = new TChem::Driver();

  Kokkos::InitializationSettings settings;
  settings.set_device_id(0);
  Kokkos::initialize(settings);

  g_tchem->setBatchSize(nBatch);
  g_tchem->createGasKineticModel(chemFile);
  g_tchem->createGasKineticModelConstData();
  g_tchem->createAerosolModel(aeroFile);
  g_tchem->setMultiphaseRHSTypename();
  g_tchem->createAerosolModelConstData();
  g_tchem->createStateVector(nBatch);
  g_tchem->getLengthOfStateVector();
  g_tchem->createNumerics(numericsFile);
  g_tchem->createNumberConcentrationVector(nBatch);
  g_tchem->createDeviceWorkViews();

}

/**
 * Finalize the model by freeing memory and finalizing Kokkos.
 */
void finalize(){
  g_tchem->freeAll();
  delete g_tchem;
  Kokkos::finalize();
}

/**
 * Set the batch size of the problem.
 */
void TChem::Driver::setBatchSize(const ordinal_type nBatch) {
   _nBatch = nBatch;
}

/**
 * Read in the solver settings from a YAML file.
 */
void TChem::Driver::createNumerics(const std::string &numerics_file) {

  YAML::Node root = YAML::LoadFile(numerics_file);
  YAML::Node solver_info = root["solver_info"];

  auto linear_solver = solver_info["linear_solver"];
  auto ls_precon = solver_info["linear_solver_preconditioning"];
  auto atol_newton = solver_info["atol_newton"];
  auto rtol_newton = solver_info["rtol_newton"];
  auto dtmin = solver_info["dtmin"];
  auto atol_time = solver_info["atol_time"];
  auto rtol_time = solver_info["rtol_time"];
  auto max_num_newton_iterations = solver_info["max_newton_iterations"];
  auto max_num_time_iterations = solver_info["max_num_time_iterations"];

  auto team_size = solver_info["team_size"];
  auto vector_size = solver_info["vector_size"];

  auto verbose = solver_info["verbose"];
  auto krylov_dimension = solver_info["krylov_dimension"];

  _linear_solver = linear_solver.as<ordinal_type>(1);
  _ls_precon = ls_precon.as<bool>(false);
  _atol_newton = atol_newton.as<real_type>(1e-10);
  _rtol_newton = rtol_newton.as<real_type>(1e-6);
  _dtmin = dtmin.as<real_type>(1e-8);
  _atol_time = atol_time.as<real_type>(1e-12);
  _rtol_time = rtol_time.as<real_type>(1e-4);

  auto atol_gas = solver_info["atol_gas"];
  auto atol_aero = solver_info["atol_aero"];
  _atol_gas = atol_gas.as<real_type>(_atol_time);
  _atol_aero = atol_aero.as<real_type>(_atol_time);
  _max_num_newton_iterations = max_num_newton_iterations.as<ordinal_type>(100);
  _max_num_time_iterations = max_num_time_iterations.as<ordinal_type>(1e3);
  _krylov_dimension = krylov_dimension.as<ordinal_type>(20);

  // If team_size and vector_size are not specified, default to -1
  _team_size = team_size.as<ordinal_type>(-1);
  _vector_size = vector_size.as<ordinal_type>(-1);

  _verbose = verbose.as<bool>(false);

}

/**
 * Create the gas kinetic model from a YAML file.
 */
void TChem::Driver::createGasKineticModel(const std::string &chem_file) {
  _chem_file = chem_file;
  _kmd = KineticModelData(_chem_file);
}

/**
 * Create the gas kinetic constant model data.
 */
void TChem::Driver::createGasKineticModelConstData() {
  printf("Creating kmcd \n");
  using interf_host_device_type = typename Tines::UseThisDevice<TChem::host_exec_space>::type;
  _kmcd_host = TChem::createNCAR_KineticModelConstData<interf_host_device_type>(_kmd);
  _kmcd_device = TChem::createNCAR_KineticModelConstData<device_type>(_kmd);
  printf("Number of Species %d \n", _kmcd_host.nSpec);
  printf("Number of Reactions %d \n", _kmcd_host.nReac);
  printf("End creating kmcd \n");

}

/**
 * Free model.
 */
void TChem::Driver::freeAll() {
  this->freeGasKineticModel();
  this->freeAerosolModel();
}

void TChem::Driver::freeGasKineticModel() {
  _chem_file = std::string();
}

void TChem::Driver::freeAerosolModel() {
  _aero_file = std::string();
}

/**
 * Create the aerosol model from a YAML file.
 */
void TChem::Driver::createAerosolModel(const std::string &aero_file) {
  _aero_file = aero_file;
  _amd = AerosolModelData(_aero_file, _kmd);
}

/**
 * Determine the mechanism type for the multiphase RHS via the aerosol model
 */
void TChem::Driver::setMultiphaseRHSTypename() {
  const std::string& rhs_typename = _amd.rhs_typename_;
  if (rhs_typename.empty()) { 
    // no mechanism specified, default to SIMPOL with no reactions
    _multiphase_rhs_typename = "SIMPOL";
  }
  // name of mechanism that uses SIMPOL scheme. NOTE: maybe use 'MONARCH mod37' in place of
  // SIMPOL elsewhere?--may get confusing since refer to SIMPOL in codebase but I
  // don't think we ever mention MONARCH. This is why I am setting type name to SIMPOL here
  else if (rhs_typename == "MONARCH mod37") { 
    _multiphase_rhs_typename = "SIMPOL";
  }
  else if (rhs_typename == "MOSAIC") {
    _multiphase_rhs_typename = "MOSAIC";
  }
  else {
    fprintf(stderr, 
      "TChem error: Multiphase mechanism %s has no defined MultiphaseRHS type\n", 
      rhs_typename.c_str());
    exit(1);
  }

}

/**
 * Create the aerosol constant model data
 */
void TChem::Driver::createAerosolModelConstData() {
  printf("Creating amcd \n");
  using interf_host_device_type = typename Tines::UseThisDevice<TChem::host_exec_space>::type;
  _amcd_host = TChem::create_AerosolModelConstData<interf_host_device_type>(_amd);
  _amcd_device = TChem::create_AerosolModelConstData<device_type>(_amd);
  printf("Number of aerosol species %d \n", _amcd_host.nSpec);
  printf("Maximum number of particles %d \n", _amcd_host.nParticles);
  printf("End creating amcd \n");
}

/**
 * Create the state vector.
 */
void TChem::Driver::createStateVector(ordinal_type nBatch) {
  const ordinal_type len = TChem::Impl::getStateVectorSize(_kmcd_host.nSpec + _amcd_host.nSpec * _amcd_host.nParticles);
  _state = real_type_2d_view_host("state dev", nBatch, len);
}

/**
 * Create number concentration vector.
 */
void TChem::Driver::createNumberConcentrationVector(ordinal_type nBatch) {
  const ordinal_type len = _amcd_host.nParticles;
  _number_concentration = real_type_2d_view_host("number_concentration", nBatch, len);
}

/**
 * Allocate persistent device work views used by doTimestep.
 */
void TChem::Driver::createDeviceWorkViews() {

  // select implementation based on multiphase RHS type
  // TODO replace with a Driver class-level template on RHS later..
  if (_multiphase_rhs_typename == "SIMPOL"){
    using RHSType = TChem::Impl::MultiphaseRHS_SIMPOL<real_type, device_type>;
    createDeviceWorkViewsImpl<RHSType>();
  }
  else if (_multiphase_rhs_typename == "MOSAIC"){
    using RHSType = TChem::Impl::MultiphaseRHS_MOSAIC<real_type, device_type>;
    createDeviceWorkViewsImpl<RHSType>();
  }
  else { // invalid rhs type
      // (maybe can remove since the setMultiphaseRHSTypename check would trigger first?)
      fprintf(stderr, "TChem error: Invalid multiphase RHS type %s\n", 
        _multiphase_rhs_typename.c_str());
      exit(1);
  }

}

template <typename RHSType>
void TChem::Driver::createDeviceWorkViewsImpl() {
  const auto stateVecDim = getLengthOfStateVector();
  _state_device = real_type_2d_view_device("state_device", _nBatch, stateVecDim);
  _number_conc_device = real_type_2d_view_device("number_conc_device", _nBatch, getNumberConcentrationVectorSize());
  _const_tracers_device = real_type_2d_view_device("const_tracers_device", _nBatch, _kmcd_host.nConstSpec);
  _temperature_device = real_type_1d_view_device("temperature_device", _nBatch);
  _pressure_device = real_type_1d_view_device("pressure_device", _nBatch);
  _n_particles_track_device =
      ordinal_type_1d_view_device("n_particles_track_device", _nBatch);

  _return_flag = ordinal_type_0d_view_device("return_flag");

  const ordinal_type n_active_gas_species = _kmcd_host.nSpec - _kmcd_host.nConstSpec;
  const ordinal_type n_condensible_gas_species = RHSType::getNumberCondensibleGases(_amcd_device); // note AMCD has to know the condensible species, must be specfied at ingest and amcd setup
  // Preconditioner-related views
  if (_ls_precon) {
    // Jacobian blocks
    _Jgg_device = real_type_3d_view_device("Jgg_device", _nBatch, n_active_gas_species, n_active_gas_species);
    _Jgp_device = real_type_4d_view_device("Jgp_device", _nBatch, _amcd_host.nParticles, n_condensible_gas_species, _amcd_host.nSpec);
    _Jpg_device = real_type_4d_view_device("Jpg_device", _nBatch, _amcd_host.nParticles, _amcd_host.nSpec, n_condensible_gas_species);
    _Jpp_device = real_type_4d_view_device("Jpp_device", _nBatch, _amcd_host.nParticles, _amcd_host.nSpec, _amcd_host.nSpec);
    // LU factor views 
    _D_device = real_type_4d_view_device("D_device", _nBatch, _amcd_host.nParticles, _amcd_host.nSpec, _amcd_host.nSpec);
    _S_device = real_type_3d_view_device("S_device", _nBatch, n_active_gas_species, n_active_gas_species);
    // Buffer for intermediate matrix-product in Schur-complement calculation
    _W_device = real_type_4d_view_device("W_device", _nBatch, _amcd_host.nParticles, _amcd_host.nSpec, n_condensible_gas_species);
  }

  // Allocate step data for MOSAIC RHS
  using MOSAIC_RHS_TYPE = TChem::Impl::MultiphaseRHS_MOSAIC<real_type, device_type>;
  if constexpr (std::is_same_v<RHSType, MOSAIC_RHS_TYPE>) {
    // instantiate mosaic model data
    _mosaic_model_data = std::make_unique<TChem::Impl::MosaicModelData<device_type>>();
    const auto& mosaic  = *_mosaic_model_data;

    ordinal_type nelectrolyte = mosaic.nelectrolyte;
    ordinal_type nrxn_aer_gl = mosaic.nrxn_aer_gl;
    ordinal_type nrxn_aer_ll = mosaic.nrxn_aer_ll;
    // [so4, no3, cl[NOT MODELED], nh4] (including Cl because we use mosaic aerosol 
    // indices in RHS flux calculation)
    ordinal_type semivol_view_size = mosaic.inh4_a + 1;

    _mosaic_kel = real_type_3d_view_device("mosaic_kel", _nBatch, _amcd_host.nParticles, semivol_view_size);
    _mosaic_kg = real_type_3d_view_device("mosaic_kg", _nBatch, _amcd_host.nParticles, semivol_view_size);
    _mosaic_aH2O_a = real_type_2d_view_device("mosaic_aH2O_a", _nBatch, _amcd_host.nParticles);
    _mosaic_Keq_ll = real_type_2d_view_device("mosaic_Keq_ll", _nBatch, nrxn_aer_ll);
    _mosaic_Keq_gl = real_type_2d_view_device("mosaic_Keq_gl", _nBatch, nrxn_aer_gl);
    _mosaic_log_gamZ = real_type_3d_view_device("mosaic_log_gamZ", _nBatch, nelectrolyte, nelectrolyte);
    _mosaic_XT_monitor = real_type_2d_view_device("mosaic_XT_monitor", _nBatch, _amcd_host.nParticles);

  }
}

/**
 * Set the number concentration vector for a given batch.
 */
void TChem_setNumberConcentrationVector(double *array, const ordinal_type iBatch){
  g_tchem->setNumberConcentrationVector(array, iBatch);
}

/**
 * Set the number concentration vector for a given batch.
 */
void TChem::Driver::setNumberConcentrationVector(double *array, const ordinal_type iBatch) {
  auto len = _amcd_host.nParticles;
  for (ordinal_type k = 0; k < len; k++){
     _number_concentration(iBatch,k) = array[k];
  }
}

/**
 * Get the state vector for a given batch.
 */
auto TChem::Driver::getStateVector(const ordinal_type iBatch) {
  auto state_at_i_batch = Kokkos::subview(_state, iBatch, Kokkos::ALL);
  return state_at_i_batch;
}

/**
 * Get the state vector for a given batch.
 */
void TChem_getStateVector(TChem::real_type *state, const ordinal_type iBatch){
  auto q = g_tchem->getStateVector(iBatch);
  auto len = TChem_getLengthOfStateVector();
  for (ordinal_type k = 0; k < len; k++) {
     state[k] = q[k];
  }
}

/**
 * Set the values of the state vector for a given batch.
 */
void TChem_setStateVector(double *array, const ordinal_type iBatch){
  g_tchem->setStateVector(array, iBatch);
}

/**
 * Set the values of the state vector for a given batch.
 */
void TChem::Driver::setStateVector(double *array, const ordinal_type iBatch) {
  auto len = TChem_getLengthOfStateVector();
  for (ordinal_type k = 0; k < len; k++){
     _state(iBatch,k) = array[k];
  }
}

/**
 * Return species name at a given index.
 */
int TChem_getSpeciesName(int * index, char* result, const std::string::size_type buffer_size){
  std::string specName = g_tchem->getSpeciesName(index);
  specName.copy(result, buffer_size);
  result[specName.length()] = '\0';
  return specName.length();
}

/**
 * Return species name at a given index.
 */
std::string TChem::Driver::getSpeciesName(int *index){
  const auto speciesNamesHost = Kokkos::create_mirror_view(_kmcd_host.speciesNames);
  int k = *index;
  std::string species_name = &_kmcd_host.speciesNames(k,0);
  return species_name;
}

/**
 * Return number of gas species in the mechanism.
 */
ordinal_type TChem_getNumberOfSpecies(){
  return g_tchem->getNumberOfSpecies();
}

ordinal_type TChem::Driver::getNumberOfSpecies() { return _kmcd_host.nSpec;}

/**
 * Return the number of aerosol species in the mechanism.
 */
ordinal_type TChem_getNumberOfAeroSpecies(){
  ordinal_type nSpec = g_tchem->getNumberOfAeroSpecies();
  return nSpec;
}

ordinal_type TChem::Driver::getNumberOfAeroSpecies() { return _amcd_host.nSpec;}

/**
 * Get the density of the aerosol species at a given index.
 */
real_type TChem_getAerosolSpeciesDensity(int *index) {
  auto density = g_tchem->getAerosolSpeciesDensity(index);
  return density;
}

real_type TChem::Driver::getAerosolSpeciesDensity(int *index) {
  return (_amcd_host.aerosol_density(*index));
}

/**
 * Get the molecular weight of the aerosol species at a given index.
 */
real_type TChem_getAerosolSpeciesMW(int *index) {
  auto mw = g_tchem->getAerosolSpeciesMW(index);
  return mw;
}

real_type TChem::Driver::getAerosolSpeciesMW(int *index) {
  return (_amcd_host.molecular_weights(*index));
}

/**
 * Get the hygroscopicity parameter kappa of the aerosol species at a given index
 */
real_type TChem_getAerosolSpeciesKappa(int *index) {
  auto kappa = g_tchem->getAerosolSpeciesKappa(index);
  return kappa;
}

real_type TChem::Driver::getAerosolSpeciesKappa(int *index) {
  return (_amcd_host.aerosol_kappa(*index));
}

/**
 * Return aerosol species name at a given index.
 */
int TChem_getAerosolSpeciesName(int * index, char* result, const std::string::size_type buffer_size){
  std::string specName = g_tchem->getAerosolSpeciesName(index);
  specName.copy(result, buffer_size);
  result[specName.length()] = '\0';
  return specName.length();
}

std::string TChem::Driver::getAerosolSpeciesName(int *index){

  std::map<int, std::string> aero_idx_sp_name;
  for (std::map<std::string, int>::iterator
        i = _amd.aerosol_sp_name_idx_.begin();
        i != _amd.aerosol_sp_name_idx_.end(); ++i)
        aero_idx_sp_name[i->second] = i->first;

  std::string species_name = aero_idx_sp_name[*index];

  return species_name;
}

/**
 * Return length of the state vector.
 */
int TChem_getLengthOfStateVector() {
  return g_tchem == nullptr ? -1 : g_tchem->getLengthOfStateVector();
}

ordinal_type TChem::Driver::getLengthOfStateVector() const {
  return Impl::getStateVectorSize(_kmcd_host.nSpec + _amcd_host.nSpec * _amcd_host.nParticles);
}

/**
 * Return the length of the number concentration vector.
 */
int TChem_getNumberConcentrationVectorSize() {
  return g_tchem == nullptr ? -1 : g_tchem->getNumberConcentrationVectorSize();
}

ordinal_type TChem::Driver::getNumberConcentrationVectorSize() const{
  return _amcd_host.nParticles;
}

/**
 * Integrate a time step of chemistry.
 */
void TChem_doTimestep(const double &del_t){
  g_tchem->doTimestep(del_t);
}

/* Return the state vector from host */
void TChem::Driver::getStateVectorHost(real_type_2d_const_view_host &view) {
  TCHEM_CHECK_ERROR(_state.span() == 0, "State vector should be constructed");
  view = real_type_2d_const_view_host(&_state(0,0), _state.extent(0), _state.extent(1));
}

/**
 * Return the number of ODE equations per batch.
 */
ordinal_type TChem_getNumberOfEquations(){
  return g_tchem == nullptr ? -1 : g_tchem->getNumberOfEquations();
}

ordinal_type TChem::Driver::getNumberOfEquations() const {
  using interf_host_device_type = typename Tines::UseThisDevice<TChem::host_exec_space>::type;
  using problem_type =
      TChem::Impl::AerosolChemistry_Problem<real_type, interf_host_device_type>;
  return problem_type::getNumberOfTimeODEs(_kmcd_host, _amcd_host);
}

/**
 * Set per-equation absolute tolerances for the time integrator.
 */
void TChem_setAbsoluteToleranceVector(double *array, ordinal_type len){
  g_tchem->setAbsoluteToleranceVector(array, len);
}

void TChem::Driver::setAbsoluteToleranceVector(double *array, ordinal_type len) {
  if (_atol_time_vec.span() == 0 ||
      static_cast<ordinal_type>(_atol_time_vec.extent(0)) != len) {
    _atol_time_vec = real_type_1d_view_host("atol_time_vec", len);
  }
  for (ordinal_type k = 0; k < len; k++) {
    _atol_time_vec(k) = array[k];
  }
}

/**
 * Set the number of particles to track for batch i_batch. Only the first n
 * particles of that batch have their aerosol RHS evaluated (and receive the
 * aerosol absolute tolerance).
 */
void TChem_setNParticlesTrack(ordinal_type n, ordinal_type i_batch){
  try {
    g_tchem->setNParticlesTrack(n, i_batch);
  } catch (const std::exception& e) {
    fprintf(stderr, "TChem error: %s\n", e.what());
    exit(1);
  }
}

void TChem::Driver::setNParticlesTrack(ordinal_type n, ordinal_type i_batch) {
  if (_amcd_host.nParticles == 0) {
    throw std::runtime_error(
        "setNParticlesTrack must be called after createAerosolModelConstData");
  }
  if (i_batch < 0 || i_batch >= _nBatch) {
    throw std::runtime_error(
        "setNParticlesTrack i_batch (" + std::to_string(i_batch) +
        ") out of range [0, " + std::to_string(_nBatch) + ")");
  }
  if (n > _amcd_host.nParticles) {
    throw std::runtime_error(
        "n_particles_track (" + std::to_string(n) + ") for batch " +
        std::to_string(i_batch) + " exceeds amcd.nParticles (" +
        std::to_string(_amcd_host.nParticles) + ")");
  }
  if (_n_particles_track.span() == 0) {
    _n_particles_track = ordinal_type_1d_view_host("n_particles_track", _nBatch);
    Kokkos::deep_copy(_n_particles_track, -1);
  }
  _n_particles_track(i_batch) = n;
}

/* Integrate a time step */
void TChem::Driver::doTimestep(const double del_t){

  // select doTimestep implementation based on multiphase RHS type
  // TODO replace with a Driver class-level template on RHS later..
  if (_multiphase_rhs_typename == "SIMPOL"){
    using RHSType = TChem::Impl::MultiphaseRHS_SIMPOL<real_type, device_type>;
    doTimestepImpl<RHSType>(del_t);
  }
  else if (_multiphase_rhs_typename == "MOSAIC"){
    using RHSType = TChem::Impl::MultiphaseRHS_MOSAIC<real_type, device_type>;
    doTimestepImpl<RHSType>(del_t);
  } 
  else { // invalid rhs type
      // (maybe can remove since the setMultiphaseRHSTypename check would trigger first?)
      fprintf(stderr, "TChem error: Invalid multiphase RHS type %s\n", 
        _multiphase_rhs_typename.c_str());
      exit(1);
  }

} // doTimestep

template <typename RHSType>
void TChem::Driver::doTimestepImpl(const double del_t){

  using VecType   = sundials::kokkos::Vector<TChem::exec_space>;
  using MatType   = sundials::kokkos::DenseMatrix<TChem::exec_space>;
  using LSType    = sundials::kokkos::DenseLinearSolver<TChem::exec_space>;
  using SizeType  = VecType::size_type;

  const auto exec_space_instance = TChem::exec_space();
  using device_type = typename Tines::UseThisDevice<TChem::exec_space>::type;
  using interf_host_device_type =
      typename Tines::UseThisDevice<TChem::host_exec_space>::type;
  using problem_type =
      TChem::Impl::AerosolChemistry_Problem<real_type, interf_host_device_type>;
  //using problem_type_device = TChem::Impl::AerosolChemistry_Problem<real_type, device_type>;
  using policy_type =
      typename TChem::UseThisTeamPolicy<TChem::exec_space>::type;

  policy_type policy(exec_space_instance, _nBatch, Kokkos::AUTO());

  if (_team_size > 0 && _vector_size > 0) {
    policy = policy_type(exec_space_instance,  _nBatch, _team_size, _vector_size);
  } else if (_team_size > 0 && _vector_size < 0) {
    policy = policy_type(exec_space_instance, _nBatch, _team_size);
  }

  auto number_of_equations = problem_type::getNumberOfTimeODEs(_kmcd_host, _amcd_host);

  using real_type_1d_view_type =
      Tines::value_type_1d_view<real_type, device_type>;
  using real_type_2d_view_type =
      Tines::value_type_2d_view<real_type, device_type>;
  using real_type_2d_view_host_type =
      Tines::value_type_2d_view<real_type, host_device_type>;

  // Create UserData
  TChem::UserData udata;

  // Per-batch number of particles to compute the RHS for (must match the
  // tolerance setting below). If the user never set it, default every batch to
  // -1, which the RHS kernel and abstol fill resolve to "all particles".
  if (_n_particles_track.span() == 0) {
    Kokkos::deep_copy(_n_particles_track_device, -1);
  } else {
    Kokkos::deep_copy(_n_particles_track_device, _n_particles_track);
  }

  udata.n_systems = _nBatch;
  Kokkos::deep_copy(_number_conc_device, _number_concentration);
  udata.aero_num_conc = _number_conc_device;
  udata.system_size = number_of_equations;
  udata.n_particles_track = _n_particles_track_device;

  // RHS model data
  udata.kmcd = _kmcd_device;
  udata.amcd = _amcd_device;
  udata.mosaic_model_data = _mosaic_model_data.get();
  udata.return_flag = _return_flag;

  // NOTE if Driver templated on RHS, might be able to abstract away mosaic specific
  // views and instead just pass udata.rhs_data 
  udata.mosaic_kel = _mosaic_kel;
  udata.mosaic_kg = _mosaic_kg;
  udata.mosaic_aH2O_a = _mosaic_aH2O_a;
  udata.mosaic_Keq_ll = _mosaic_Keq_ll;
  udata.mosaic_Keq_gl = _mosaic_Keq_gl;
  udata.mosaic_log_gamZ = _mosaic_log_gamZ; 
  udata.mosaic_XT_monitor = _mosaic_XT_monitor; 

  // preconditioning views
  udata.Jgg = _Jgg_device;
  udata.Jgp = _Jgp_device;
  udata.Jpg = _Jpg_device;
  udata.Jpp = _Jpp_device;
  udata.D = _D_device;
  udata.S = _S_device;
  udata.W = _W_device;

  // Create the SUNDIALS context
  sundials::Context sunctx;

  // Set the initial time to be zero.
  const sunrealtype T0 = SUN_RCONST(0.0);

  SizeType length{static_cast<SizeType>(_nBatch * number_of_equations)};
  VecType y{length, sunctx};
  real_type_2d_view_type y2d((y.View()).data(), _nBatch, number_of_equations);

  const ordinal_type n_active_gas_species = _kmcd_host.nSpec - _kmcd_host.nConstSpec;
  using range_type = Kokkos::pair<ordinal_type, ordinal_type>;
  const ordinal_type level = 1;

  Kokkos::deep_copy(_state_device, _state);

  const ordinal_type n_gas_spec = _kmcd_device.nSpec;
  const ordinal_type n_gas_spec_constant = _kmcd_device.nConstSpec;
  const ordinal_type total_n_species = _kmcd_device.nSpec  +
      _amcd_device.nParticles * _amcd_device.nSpec;

  // Local aliases for lambda capture (avoids capturing 'this' on GPU)
  auto state_device = _state_device;
  auto temperature = _temperature_device;
  auto pressure = _pressure_device;
  auto const_tracers = _const_tracers_device;

  Kokkos::parallel_for(
    "fill_y", Kokkos::RangePolicy<TChem::exec_space>(0, _nBatch),
    KOKKOS_LAMBDA(const SizeType i) {
      const real_type_1d_view_type state_at_i =
            Kokkos::subview(state_device, i, Kokkos::ALL());
      TChem::Impl::StateVector<real_type_1d_view_type> sv_at_i(total_n_species, state_at_i);
      temperature(i) = sv_at_i.Temperature();
      pressure(i) = sv_at_i.Pressure();
      const real_type_1d_view_type Ys = sv_at_i.MassFractions();

      const auto activeYs = Kokkos::subview(Ys, range_type(0, n_active_gas_species));
      const auto constYs  = Kokkos::subview(Ys, range_type(n_active_gas_species, n_gas_spec));
      const real_type_1d_view_type partYs = Kokkos::subview(Ys,
            range_type(n_gas_spec, total_n_species));

      for (ordinal_type j = 0; j < n_active_gas_species; ++j){
        y2d(i, j) = activeYs(j);
      }

      for (ordinal_type j = n_active_gas_species; j < total_n_species - n_gas_spec_constant; ++j)
      {
        y2d(i, j) = partYs(j - n_active_gas_species);
      }

      for (ordinal_type j = 0; j < n_gas_spec_constant; ++j){
        const_tracers(i, j) = constYs(j);
      }
  });

  udata.temperature = _temperature_device;
  udata.pressure = _pressure_device;
  udata.const_tracers = _const_tracers_device;

  // Create vector of absolute tolerances
  // Tolerances are set per-equation type:
  //   Gas species:               atol_gas
  //   Tracked aerosol particles: atol_aero (scale-appropriate for small masses)
  //   Remaining aerosol particles: atol_ignore (effectively ignored)
  VecType abstol{length, sunctx};
  {
    const ordinal_type neq = number_of_equations;
    const ordinal_type n_gas = n_active_gas_species;
    const ordinal_type n_aero_spec = _amcd_host.nSpec;
    const ordinal_type n_particles_max = _amcd_host.nParticles;
    const real_type atol_gas    = _atol_gas;
    const real_type atol_aero   = _atol_aero;
    const real_type atol_ignore = 1.0;
    const auto n_particles_track = _n_particles_track_device;
    real_type_2d_view_type abstol2d((abstol.View()).data(), _nBatch, neq);
    Kokkos::parallel_for(
      "fill_abstol", Kokkos::RangePolicy<TChem::exec_space>(0, _nBatch),
      KOKKOS_LAMBDA(const ordinal_type i) {
        // Resolve the per-batch tracked particles: -1 means track all particles.
        const ordinal_type n_part_i =
            n_particles_track(i) < 0 ? n_particles_max : n_particles_track(i);
        const ordinal_type n_aero_tracked = n_part_i * n_aero_spec;
        // Gas species
        for (ordinal_type j = 0; j < n_gas; ++j) {
          abstol2d(i, j) = atol_gas;
        }
        // Tracked aerosol particles (first n_part_i particles)
        for (ordinal_type j = n_gas; j < n_gas + n_aero_tracked; ++j) {
          abstol2d(i, j) = atol_aero;
        }
        // Remaining aerosol particles (ignored)
        for (ordinal_type j = n_gas + n_aero_tracked; j < neq; ++j) {
          abstol2d(i, j) = atol_ignore;
        }
      });
    Kokkos::fence();
  }

  // TODO not quite sure where to put this yet..
  // Pre-integration: Fill RHS views that remain fixed over integration step
  // For MOSAIC, this includes kelvin terms, mass transfer coefficients, and thermo consts
  RHSType::computeStepData(udata, y2d);

  // Create CVODE using Backward Differentiation Formula methods
  void* cvode_mem = CVodeCreate(CV_BDF, sunctx);

  // Initialize the integrator and set the ODE right-hand side function
  int retval = CVodeInit(cvode_mem, TChem::AerosolChemistry_CVODE_K::f<RHSType>, T0, y);

  retval = CVodeSetMaxNumSteps(cvode_mem, _max_num_time_iterations);
  retval = CVodeSetMinStep(cvode_mem, _dtmin);
  // Attach the user data structure
  udata.cvode_mem = cvode_mem;
  retval = CVodeSetUserData(cvode_mem, &udata);

  // Specify the scalar relative tolerance and vector absolute tolerances
  retval = CVodeSVtolerances(cvode_mem, SUN_RCONST(_rtol_time), abstol);

   // Create the matrix and linear solver objects
  std::unique_ptr<sundials::ConvertibleTo<SUNMatrix>> A;
  std::unique_ptr<sundials::ConvertibleTo<SUNLinearSolver>> LS;

  ordinal_type per_team_extent = 0;

  int pretype; 
  if (_ls_precon){
    pretype = SUN_PREC_RIGHT; // precondition krylov solvers on the right
  } else {
    pretype = SUN_PREC_NONE;
  }

  using rhs_data_type = typename RHSType::data_type;
  // container for model data (like amcd, kmcd, mosaic model data) and integration
  // step data (used by MOSAIC)
  rhs_data_type rhs_data = RHSType::getData(udata); 

  // Select linear solver to attach to CVODE
  if (_linear_solver == 1){
    // SUNDIALS Sparse GMRES (unbatched)
    LS = std::make_unique<sundials::experimental::SUNLinearSolverView>(
      SUNLinSol_SPGMR(y, pretype, _krylov_dimension, sunctx));
  } else if (_linear_solver == 2){
    // Kokkos-Kernels Batched GMRES 
    // Create a MultiphaseRHSFunctor object for the batch of teams
    using RHSFunctorType = TChem::Impl::MultiphaseRHSFunctor<RHSType>;
    RHSFunctorType rhs_functor(_number_conc_device, _const_tracers_device,
      _temperature_device, _pressure_device, rhs_data,
      _n_particles_track_device);

    ordinal_type system_size = number_of_equations;
    ordinal_type n_systems = static_cast<ordinal_type>(_nBatch);

    // Create linear solver
    SUNLinearSolver bgmr = TChem::SUNLinSol_BatchedGMRES<RHSType>(
      y, pretype, _krylov_dimension, system_size, n_systems, rhs_functor, policy, sunctx);

    //if (check_ptr(bgmr, "SUNLinSol_BatchedGMRES")) { return 1; }
    // Diagnostic printing (once per Newton solve, turn off/on with --verbose)
    //TChem::SUNLinSol_BatchedGMRESSetVerbose<RHSType>(bgmr, _verbose);

    LS = std::make_unique<sundials::experimental::SUNLinearSolverView>(std::move(bgmr));
  } else { // catch for solver type not in (1, 2)
      fprintf(stderr, "TChem error: Invalid linear solver type %d\n", _linear_solver);
      exit(1);
  }
  
  // Attach the linear solver to CVODE
  retval = CVodeSetLinearSolver(cvode_mem, LS->Convert(), nullptr);
  check_flag(retval, "CVodeSetLinearSolver");

  // Attach preconditioning functions to CVODE
  if (_ls_precon) {
    // only SPGMR uses the batch-level psolve routine, BGMR ignores it and instead 
    // calls the team-level SchurPrecon.team_solve within the BGMR functor. 
    retval = CVodeSetPreconditioner(cvode_mem,
      TChem::AerosolChemistry_CVODE_K::schur_psetup<RHSType>,
      TChem::AerosolChemistry_CVODE_K::schur_psolve<RHSType>);
    check_flag(retval, "CVodeSetPreconditioner");
  }

  per_team_extent = RHSType::getWorkSpaceSize(rhs_data); // scratch size needed for rhs

  const ordinal_type per_team_scratch =
    TChem::Scratch<real_type_1d_view_type>::shmem_size(per_team_extent);
  policy.set_scratch_size(level, Kokkos::PerTeam(per_team_scratch));
  udata.policy = policy;

  // Integrate from T0 to del_t in a single CVode call
  sunrealtype t = T0;
  retval = CVode(cvode_mem, SUN_RCONST(del_t), y, &t, CV_NORMAL);
  exec_space_instance.fence();
  ordinal_type cvode_return_flag = check_flag(retval, "CVode");
  if (cvode_return_flag == 1) {
    char* flagname = CVodeGetReturnFlagName(retval);
    fprintf(stderr, 
      "CVode failed with flag %d (%s) at t = %g (del_t = %g)\n", 
      retval, flagname, t, del_t);
    exit(cvode_return_flag);
  }

  sundials::kokkos::CopyFromDevice(y);
  Kokkos::fence();

  real_type_2d_view_host_type y2d_h((y.HostView()).data(), udata.n_systems, udata.system_size);

  // Copy results back.
  // ENV_OFFSET skips the 3 environmental scalars (Temperature, Pressure, Density)
  // that occupy the leading entries of the state vector.
  constexpr ordinal_type ENV_OFFSET = 3;
  for (ordinal_type i = 0; i < _nBatch; ++i) {
    for (ordinal_type j = 0; j < n_active_gas_species; ++j){
      _state(i, j + ENV_OFFSET) = y2d_h(i, j);
    }

    for (ordinal_type j = n_active_gas_species; j < total_n_species - _kmcd_host.nConstSpec; ++j){
      _state(i, j + ENV_OFFSET + _kmcd_host.nConstSpec) = y2d_h(i, j);
    }
  }

  if (_verbose) {
    //print_cvode_statistics(cvode_mem);
    CVodePrintAllStats(cvode_mem, stdout, SUN_OUTPUTFORMAT_CSV);
  };

  CVodeFree(&cvode_mem);

}
