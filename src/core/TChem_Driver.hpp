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
#include <TChem_KineticModelData.hpp>
#include <TChem_KineticModelNCAR_ConstData.hpp>
#include <TChem_AerosolModelData.hpp>
#include <TChem_Impl_MOSAIC_ModelData.hpp> // TODO include this here or elsewhere?
#include <TChem_Util.hpp>

namespace TChem {

struct Driver {

public:

   using real_type_1d_view_host        = TChem::real_type_1d_view_host;
   using real_type_2d_view_host        = TChem::real_type_2d_view_host;
   using real_type_1d_view_device      = TChem::real_type_1d_view;
   using real_type_2d_view_device      = TChem::real_type_2d_view;
   using real_type_3d_view_device      = TChem::real_type_3d_view;
   using real_type_4d_view_device      = TChem::real_type_4d_view;
   using ordinal_type_1d_view_host     = TChem::ordinal_type_1d_view_host;
   using ordinal_type_0d_view_device   = TChem::ordinal_type_0d_view;
   using ordinal_type_1d_view_device   = TChem::ordinal_type_1d_view;

   using host_exec_space   = Kokkos::DefaultHostExecutionSpace;
   using host_device_type  = typename Tines::UseThisDevice<TChem::host_exec_space>::type;
   using device_type       = typename Tines::UseThisDevice<exec_space>::type;

   // Input files
   std::string _chem_file, _aero_file;

   ordinal_type _team_size;
   ordinal_type _vector_size;

   // State vector
   ordinal_type _nBatch;
   void setBatchSize(ordinal_type nBatch);
   real_type_2d_view_host _state;
   real_type_2d_view_host _number_concentration;
   void createStateVector(ordinal_type nBatch);
   ordinal_type getLengthOfStateVector() const;
   auto getStateVectorSize();
   auto getStateVector(const ordinal_type iBatch);
   void setStateVector(double *array, const ordinal_type iBatch);
   void getStateVectorHost(real_type_2d_const_view_host &view);
   ordinal_type getNumberConcentrationVectorSize() const;
   void setNumberConcentrationVector(double *array, const ordinal_type iBatch);

   // Gas variables
   TChem::KineticModelData _kmd;
   TChem::KineticModelNCAR_ConstData<host_device_type> _kmcd_host;
   TChem::KineticModelNCAR_ConstData<device_type> _kmcd_device;
   void createGasKineticModel(const std::string &chem_file);
   void createGasKineticModelConstData();

   // Return number of gas species
   ordinal_type getNumberOfSpecies();
   // Return gas species name
   std::string getSpeciesName(int *index);

   // Aerosol variables
   TChem::AerosolModelData _amd;
   TChem::AerosolModel_ConstData<host_device_type> _amcd_host;
   TChem::AerosolModel_ConstData<device_type> _amcd_device;
   // unique_ptr allows avoiding mmd allocation when driver is created
   std::unique_ptr<TChem::Impl::MosaicModelData<device_type>> _mosaic_model_data; 
   std::string _multiphase_rhs_typename;
   void createAerosolModel(const std::string &aero_file);
   void setMultiphaseRHSTypename();
   void createAerosolModelConstData();
   void createNumberConcentrationVector(const ordinal_type iBatch);
   // Return number of aerosol species
   ordinal_type getNumberOfAeroSpecies();
   // Return aerosol species information
   std::string getAerosolSpeciesName(int *index);
   real_type getAerosolSpeciesDensity(int *index);
   real_type getAerosolSpeciesMW(int *index);
   real_type getAerosolSpeciesKappa(int *index);

   // Persistent device work views (allocated once, reused each timestep) ------
   real_type_2d_view_device _state_device;
   real_type_2d_view_device _number_conc_device;
   real_type_2d_view_device _const_tracers_device;
   real_type_1d_view_device _temperature_device;
   real_type_1d_view_device _pressure_device;
   // Preconditioner views
   real_type_3d_view_device _Jgg_device;
   real_type_4d_view_device _Jgp_device;
   real_type_4d_view_device _Jpg_device;
   real_type_4d_view_device _Jpp_device;
   real_type_4d_view_device _D_device;
   real_type_3d_view_device _S_device;
   real_type_4d_view_device _W_device;
   // Integration step views (data held fixed across each doTimestep call)
   real_type_3d_view_device _mosaic_kel;  // Kelvin effect term per system/particle/species
   real_type_3d_view_device _mosaic_kg;   // Mass transfer coeff per system/particle/species
   real_type_2d_view_device _mosaic_aH2O_a;  // Aerosol water per system/particle
   real_type_2d_view_device _mosaic_Keq_ll; // Equil const for liquid-liquid reactions
   real_type_2d_view_device _mosaic_Keq_gl; // Equil const for gas-liquid reactions
   real_type_3d_view_device _mosaic_log_gamZ; // logarithm of electrolyte activity coeffs
   real_type_2d_view_device _mosaic_XT_monitor; // sulfate ratio per system/particle (require regime (sulfate poor/rich) remains constant throughout integration step)
   
   ordinal_type_0d_view_device _return_flag;

   void createDeviceWorkViews();
   template <typename RHSType> void createDeviceWorkViewsImpl();

   // Integrate a single time step
   void doTimestep(const double del_t);
   template <typename RHSType> void doTimestepImpl(const double del_t);

   // Time integration information
   ordinal_type _linear_solver; // Linear solver attached to CVODE
   bool _ls_precon; // Enable preconditioning for Krylov linear solvers
   real_type _atol_newton; // Absolute tolerance used in Newton solver
   real_type _rtol_newton; // Relative tolerance used in Newton solver
   real_type _dtmin; // Minimum time step size (s).
   real_type _atol_time; // Absolute tolerance used for adaptive time stepping
   real_type _rtol_time; // Relative tolerance used for adaptive time stepping
   real_type _atol_gas;  // Absolute tolerance for gas species equations
   real_type _atol_aero; // Absolute tolerance for aerosol species equations
   real_type_1d_view_host _atol_time_vec; // Per-equation absolute tolerances
   ordinal_type _max_num_newton_iterations; // Maximum number of Newton iterations
   ordinal_type _max_num_time_iterations; // Maximum number of time iterations
   ordinal_type _krylov_dimension; // Max Krylov subspace dimension for GMRES solver
   bool _verbose; // Enable verbose solver information

   // Per-equation tolerance control
   ordinal_type getNumberOfEquations() const;
   void setAbsoluteToleranceVector(double *array, ordinal_type len);

   // Per-batch number of particles to track in RHS evaluation (entry -1 = all).
   // Empty until the user sets it; doTimestep then defaults every batch to -1.
   ordinal_type_1d_view_host _n_particles_track;
   ordinal_type_1d_view_device _n_particles_track_device;
   void setNParticlesTrack(ordinal_type n, ordinal_type i_batch);

   // Read in time integration information
   void createNumerics(const std::string &numerics_file);

   // Clean up
   void freeAll();
   void freeGasKineticModel();
   void freeAerosolModel();
};
} // namespace TChem

extern "C" void initialize(const char* gasFile, const char* aeroFile,
                           const char* numericsFile,
                           const TChem::ordinal_type nBatch);
extern "C" void finalize();
extern "C" TChem::ordinal_type TChem_getNumberOfSpecies();
extern "C" void TChem_getAllStateVectorHost(TChem::real_type *view);
extern "C" int TChem_getLengthOfStateVector();
extern "C" void TChem_getStateVector(TChem::real_type *array,
                                     const TChem::ordinal_type iBatch);
extern "C" void TChem_setStateVector(TChem::real_type *array,
                                     const TChem::ordinal_type iBatch);
extern "C" int TChem_getSpeciesName(int* index, char* result,
                                    const std::string::size_type buffer_size);
extern "C" void TChem_doTimestep(const double &del_t);
extern "C" int TChem_getStateVectorSize();
extern "C" void TChem_getAllStateVectorHost(TChem::real_type *view);
extern "C" int TChem_getNumberConcentrationVectorSize();
extern "C" TChem::ordinal_type TChem_getNumberOfAeroSpecies();
extern "C" int
TChem_getAerosolSpeciesName(int* index, char* result,
                            const std::string::size_type buffer_size);
extern "C" double TChem_getAerosolSpeciesDensity(int* index);
extern "C" double TChem_getAerosolSpeciesMW(int* index);
extern "C" double TChem_getAerosolSpeciesKappa(int* index);
extern "C" void
TChem_setNumberConcentrationVector(TChem::real_type *array,
                                   const TChem::ordinal_type iBatch);
extern "C" void TChem_setNParticlesTrack(TChem::ordinal_type n,
                                         TChem::ordinal_type i_batch);
extern "C" TChem::ordinal_type TChem_getNumberOfEquations();
extern "C" void TChem_setAbsoluteToleranceVector(double *array,
                                                  TChem::ordinal_type len);
