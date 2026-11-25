#pragma once
// MultiphaseRHSFunctor constructs per-system problems via MultiphaseRHSFunctor::team_slice()
// and the corresponding system RHS f(x) can be evaluated via its operator() method.
// This is used by the BatchedGMRES solver and its matrix-free method (JacvecFDTeam) to 
// construct linear systems for each team.
#include <Kokkos_Core.hpp>
#include "TChem.hpp"   // TChem::Impl::StateVector, Tines views, ordinal_type, etc.
#include "TChem_Impl_Aerosol_RHS.hpp"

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

        // configure the per-system problem on a shallow copy of *this
        // allows us to return a member slice of each view and call operator() to evaluate the member's RHS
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

    // team-collective whole-vector RHS: fills f_out with f(x) using the whole team.
    template <typename MemberType, typename InView, typename OutView>
    KOKKOS_INLINE_FUNCTION
    void operator()(const MemberType& member, const InView& x, const OutView& f_out) const {
        //problem.computeFunction(member, x, f_out);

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