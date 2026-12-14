#ifndef __TCHEM_IMPL_MULTIPHASERHSFUNCTOR_HPP__
#define __TCHEM_IMPL_MULTIPHASERHSFUNCTOR_HPP__
// MultiphaseRHSFunctor constructs per-system problems via MultiphaseRHSFunctor::team_slice()
// and the corresponding system RHS f(x) can be evaluated via its operator() method.
// This is used by the BatchedGMRES solver and its matrix-free method (JacvecFDTeam) to 
// construct linear systems for each team.
//
// NOTE (SF 12/2/26): If RHS structs are refactored to operate through instantiation, 
// then the per-system slicing this struct conducts could be folded into RHS structs. 
// This slicing would then be mirrored by a slicing routine for the RHS data (for the
// SIMPOL RHS, the RHS data slicing doesnt really matter because the rhs data is just
// amcd and kmcd, and those are shared across all systems--however, for a more complex
// RHS like MOSAIC, the rhs data per system varies since we need to pass views for the 
// kelvin effect within each system/particle/gas species, activity coefficients, 
// equilibrium constants that vary with temperature, etc.) 
//
#include <Kokkos_Core.hpp>
#include "TChem.hpp"   // TChem::Impl::StateVector, Tines views, ordinal_type, etc.
#include "TChem_Impl_Aerosol_RHS.hpp" // better place for this?
#include "TChem_Impl_MultiphaseRHS_MOSAIC.hpp" 

namespace TChem {
namespace Impl {

template <typename RHSType>
struct MultiphaseRHSFunctor {

    // typedefs
    using device_type               = typename RHSType::device_type;
    using real_type                 = typename RHSType::real_type;
    using ordinal_type              = TChem::ordinal_type;
    using real_type_1d_view_type    = typename RHSType::real_type_1d_view_type;
    using real_type_2d_view_type    = Tines::value_type_2d_view<real_type,device_type>;
    using ordinal_type_1d_view_type = Tines::value_type_1d_view<ordinal_type,device_type>;
    using rhs_type                  = RHSType;
    using rhs_data_type             = typename RHSType::data_type;

    // members: the batched form holds the whole multi-system batch; the sliced form
    // (returned by team_slice) additionally carries a per-system-configured `problem`.

    // batch-level member views
    real_type_2d_view_type          num_concentration;
    real_type_2d_view_type          const_tracers;
    real_type_1d_view_type          temperature;
    real_type_1d_view_type          pressure;
    rhs_data_type                   rhs_data;
    ordinal_type_1d_view_type       n_particles_track;

    // team-level member subviews / scalar values
    real_type_1d_view_type          num_concentration_at_i;
    real_type_1d_view_type          const_tracers_at_i;
    real_type                       temperature_at_i;
    real_type                       pressure_at_i;
    ordinal_type                    n_particles_track_at_i;
    real_type_1d_view_type          work_at_i;
    bool slice_flag;

    // constructor (batched form; `problem` left default-constructed)
    MultiphaseRHSFunctor(
           const real_type_2d_view_type& num_concentration_in,
           const real_type_2d_view_type& const_tracers_in,
           const real_type_1d_view_type& temperature_in,
           const real_type_1d_view_type& pressure_in,
           const rhs_data_type& rhs_data_in,
           const ordinal_type_1d_view_type& n_particles_track_in)
         : num_concentration(num_concentration_in),
           const_tracers(const_tracers_in),
           temperature(temperature_in),
           pressure(pressure_in),
           rhs_data(rhs_data_in),
           n_particles_track(n_particles_track_in) {
            // flag for catching operator() called on unsliced version of MultiphaseRHSFunctor
            slice_flag = false; 
    }

    // Per-system slice
    KOKKOS_INLINE_FUNCTION
    MultiphaseRHSFunctor team_slice(int i_member, real_type_1d_view_type work) const {
        
        auto num_conc_at_i = Kokkos::subview(num_concentration, i_member, Kokkos::ALL());
        auto constYs_i = Kokkos::subview(const_tracers, i_member, Kokkos::ALL());
        const ordinal_type n_part_i =
            (n_particles_track.span() == 0 || n_particles_track(i_member) < 0) 
            ? rhs_data.amcd.nParticles : n_particles_track(i_member);

        // configure the per-system problem on a shallow copy of *this, return system
        // level slice of each member view
        MultiphaseRHSFunctor sliced = *this; // already assigns rhs_data
        sliced.num_concentration_at_i       = num_conc_at_i;
        sliced.const_tracers_at_i           = constYs_i;
        sliced.temperature_at_i             = temperature(i_member);
        sliced.pressure_at_i                = pressure(i_member);
        sliced.n_particles_track_at_i       = n_part_i;
        sliced.work_at_i                    = work; 
        sliced.slice_flag = true;
        return sliced;
    }

    // Compute system-level RHS f_out at state x
    template <typename MemberType, typename InView, typename OutView>
    KOKKOS_INLINE_FUNCTION
    void operator()(const MemberType& member, const InView& x, const OutView& f_out) const {

        // check if trying to call operator on non-sliced MultiphaseRHSFunctor
        if (!slice_flag){
            Kokkos::abort("Calling MultiphaseRHSFunctor::operator() with unsliced views");
        }

        RHSType::team_invoke(member, temperature_at_i, pressure_at_i, 
            num_concentration_at_i, x, const_tracers_at_i, f_out, work_at_i, rhs_data,
            n_particles_track_at_i);
        member.team_barrier(); 
    }

};

} // namespace Impl
} // namespace TChem

#endif
