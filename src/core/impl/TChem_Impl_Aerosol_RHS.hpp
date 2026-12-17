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
#ifndef __TCHEM_IMPL_AEROSOL_RHS_HPP__
#define __TCHEM_IMPL_AEROSOL_RHS_HPP__

#include "TChem_Impl_SIMPOL_phase_transfer.hpp"
#include "TChem_Impl_ReactionRatesAerosol.hpp"
namespace TChem {
namespace Impl {

template<typename ValueType, typename DeviceType>
struct MultiphaseRHS_SIMPOL
{
  // TODO LATER: We currently access RHS member functions without instantiating an 
  // instance of the RHS (i.e., MultiphaseRHS_SIMPOL::team_invoke()...). Personally, 
  // I'm thinking it may be cleaner to instantiate a RHS object, particularly because
  // the current approach requires intermediate code to create team level slices and then
  // call the team invoke (e.g., MultiphaseRHSFunctor)
  using value_type = ValueType;
  using device_type = DeviceType;
  using scalar_type = typename ats<value_type>::scalar_type;

  using real_type = scalar_type;
  /// sacado is value type
  using value_type_1d_view_type = Tines::value_type_1d_view<value_type,device_type>;
  using value_type_2d_view_type = Tines::value_type_2d_view<value_type,device_type>;
  using real_type_1d_view_type = Tines::value_type_1d_view<real_type,device_type>;
  using real_type_2d_view_type = Tines::value_type_2d_view<real_type,device_type>;
  using ordinal_type_0d_view_type = Tines::value_type_0d_view<ordinal_type, device_type>;
  using ordinal_type_1d_view_type = Tines::value_type_1d_view<ordinal_type,device_type>;
  using const_real_type_1d_view_type = Tines::value_type_1d_view<const real_type,device_type>;
  using aerosol_model_data_type= AerosolModel_ConstData<device_type>;
  using kinetic_model_data_type= KineticModelNCAR_ConstData<device_type>;

  // RHS data set at the start of each integration step (SIMPOL doesn't use this)
  struct step_data_type {};

  // RHS data object (used as a generic data container by functions that call RHS
  // like RHS Functor, Preconditioner, etc to size RHS scratch work view)
  struct data_type { 
    kinetic_model_data_type kmcd;
    aerosol_model_data_type amcd;
    ordinal_type_0d_view_type return_flag; // (0=normal, 1=recov. fail, -1=unrecov. fail)
    step_data_type step_data; // TODO could potentially add [[no_unique_address]] to set size to 0 bytes?
  };

  template <typename UserDataType>
  static data_type getData(const UserDataType& udata) {
    return data_type{udata.kmcd, udata.amcd, udata.return_flag, step_data_type{}};
  }

  // Setup work for the RHS held fixed over each integration step (called at start
  // of doTimestep in Driver). For SIMPOL this is a no-op function stub.
  template <typename UserDataType>
  static void computeStepData(const UserDataType& udata, const real_type_2d_view_type& y) { 

  }

  KOKKOS_INLINE_FUNCTION
  static ordinal_type getWorkSpaceSize(const data_type& rhs_data)
  {
    using reaction_rates_gas = TChem::Impl::ReactionRatesAerosol<real_type, device_type >;
    ordinal_type workspace_size = reaction_rates_gas::getWorkSpaceSize(rhs_data.kmcd);
    return workspace_size;
  }

  KOKKOS_INLINE_FUNCTION 
  static ordinal_type getNumberCondensibleGases(const aerosol_model_data_type& amcd)
  {
    ordinal_type n_condensible_gas_species = amcd.nSimpol_tran;
    return n_condensible_gas_species;
  }

  KOKKOS_INLINE_FUNCTION 
  static ordinal_type getNumberActiveGases(const kinetic_model_data_type& kmcd)
  {
    ordinal_type n_active_gas_species = kmcd.nSpec - kmcd.nConstSpec;
    return n_active_gas_species;
  }


  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void team_invoke(const MemberType& member,
    const real_type& t,
    const real_type& p,
    const real_type_1d_view_type& number_conc,
    const real_type_1d_view_type& state,
    const real_type_1d_view_type& const_X,
    const real_type_1d_view_type& omega,
    const real_type_1d_view_type& work,
    const data_type& rhs_data,
    const ordinal_type n_particles_rhs
    )
  {
    const auto& kmcd = rhs_data.kmcd;
    const auto& amcd = rhs_data.amcd;

    if (n_particles_rhs > amcd.nParticles) {
      Kokkos::abort("n_particles_rhs exceeds amcd.nParticles");
    }
   // set omega(rhs) to zero, because we are using Kokkos::atomic_add.
    Kokkos::parallel_for(
      Kokkos::TeamVectorRange(member, omega.extent(0)),
       [&](const ordinal_type& i) {
      omega(i) = 0.0;
    });
    // 1. update RHS of gas species
    using reaction_rates_gas = TChem::Impl::ReactionRatesAerosol<real_type, device_type >;
    reaction_rates_gas::team_invoke(member,
                         t,
                         p,
                         state,
                         const_X,
                         omega,
                         // work arrays
                         work,
                         kmcd);
    // 2. update RHS of gas and aerosol species (only for tracked particles)
    using SIMPOL_single_particle_type = TChem::Impl::SIMPOL_single_particle<real_type, device_type >;
    Kokkos::parallel_for(
      Kokkos::TeamVectorRange(member, n_particles_rhs),
       [&](const ordinal_type& i_part) {
    for (size_t i_simpol = 0; i_simpol < amcd.nSimpol_tran; i_simpol++)
    {
    SIMPOL_single_particle_type
    ::team_invoke(member, i_part,i_simpol,
                  t, p, number_conc,
                  state, omega,
                  amcd);
    }// i_simpol
    });// i_part

#if defined(TCHEM_ENABLE_SERIAL_TEST_OUTPUT)
  printf("omega.extent(0) %d \n",omega.extent(0));
  printf("---RHSs--\n");
  printf("omega(%d) %e \n",0,omega(0));
  for (ordinal_type i_part = 0; i_part < amcd.nParticles; i_part++)
  {
    ordinal_type is = amcd.nSpec_gas + i_part*amcd.nSpec;
    for (ordinal_type i = 0; i < amcd.nSpec; i++)
    {
      printf("omega(%d) %e \n",is+i,omega(is+i));
    }
  }
#endif
  }

  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void team_invoke_gas(const MemberType& member,
    const real_type& t,
    const real_type& p,
    const real_type_1d_view_type& number_conc,
    const real_type_1d_view_type& state,
    const real_type_1d_view_type& const_X,
    const real_type_1d_view_type& omega,
    const real_type_1d_view_type& work,
    const data_type& rhs_data,
    const ordinal_type n_particles_rhs
    )
  {

    const auto& kmcd = rhs_data.kmcd;
    const auto& amcd = rhs_data.amcd;

    if (n_particles_rhs > amcd.nParticles) {
      Kokkos::abort("n_particles_rhs exceeds amcd.nParticles");
    }

    // set omega(rhs) to zero, because we are using Kokkos::atomic_add.
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, omega.extent(0)),
      [&](const ordinal_type& i) {
        omega(i) = 0.0;
    });

    // RHS of gas species
    using reaction_rates_gas = TChem::Impl::ReactionRatesAerosol<real_type, device_type >;
    reaction_rates_gas::team_invoke(member, t, p, state, const_X, omega, work, kmcd);

  }


  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void team_invoke_per_particle_gas_contrib(
    const MemberType& member,
    const real_type& t,
    const real_type& p,
    const real_type_1d_view_type& number_conc,
    const real_type_1d_view_type& state,
    const real_type_1d_view_type& particle_tendency,
    const real_type_2d_view_type& gas_tendency_contrib,
    const real_type_1d_view_type& work, // unused
    const data_type& rhs_data,
    const ordinal_type n_particles_rhs
    )
    {

    const auto& amcd = rhs_data.amcd;

    if (n_particles_rhs > amcd.nParticles) {
      Kokkos::abort("n_particles_rhs exceeds amcd.nParticles");
    }

    // set tendency views to zero
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, particle_tendency.extent(0)),
       [&](const ordinal_type& i) {
      particle_tendency(i) = 0.0;
    });

    Kokkos::parallel_for(Kokkos::TeamVectorMDRange(member, 
      gas_tendency_contrib.extent(0), gas_tendency_contrib.extent(1)),
      [&](const int i, const int j) {
          gas_tendency_contrib(i, j) = 0.0;
    });

    member.team_barrier();

    // Compute per-particle contributions to RHS of gas and aerosol species (only for tracked particles)
     using AeroRHSFluxType = TChem::Impl::SIMPOL_single_particle<real_type, device_type >;
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, n_particles_rhs),
       [&](const ordinal_type& i_part) {
        // Note: flatten simpol loop into teamvectorrange?
        for (size_t i_simpol = 0; i_simpol < amcd.nSimpol_tran; i_simpol++)
        {
        AeroRHSFluxType::team_invoke_per_particle_gas_contrib(
          member, i_part,i_simpol, t, p, number_conc, state, 
          particle_tendency, gas_tendency_contrib, amcd);

    }// i_simpol
    });// i_part

    }
};
} // namespace Impl
} // namespace TChem

#endif
