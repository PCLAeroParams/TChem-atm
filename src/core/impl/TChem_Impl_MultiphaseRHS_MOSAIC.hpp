#ifndef __TCHEM_IMPL_MOSAIC_RHS_HPP__
#define __TCHEM_IMPL_MOSAIC_RHS_HPP__

#include "TChem_Impl_ReactionRatesAerosol.hpp"
#include "TChem_Impl_MultiphaseRHS_MOSAIC_Fluxes.hpp"
#include "TChem_Impl_MOSAIC.hpp"
#include "TChem_Util.hpp" // for gas constant

namespace TChem {
namespace Impl {

template<typename ValueType, typename DeviceType>
struct MultiphaseRHS_MOSAIC
{
    
    using value_type = ValueType;
    using device_type = DeviceType;
    using scalar_type = typename ats<value_type>::scalar_type;

    using real_type = scalar_type;
    using real_type_1d_view_type = Tines::value_type_1d_view<real_type,device_type>;
    using real_type_2d_view_type = Tines::value_type_2d_view<real_type,device_type>;
    using real_type_3d_view_type = Tines::value_type_3d_view<real_type,device_type>;
    using ordinal_type_0d_view_type = Tines::value_type_0d_view<ordinal_type, device_type>;
    using aerosol_model_data_type = AerosolModel_ConstData<device_type>;
    using kinetic_model_data_type = KineticModelNCAR_ConstData<device_type>;

    /*
    // RHS Model configuration, fixed over lifetime of simulation (share across systems)
    struct ModelDataType { 
        kinetic_model_data_type kmcd;
        aerosol_model_data_type amcd;
        MosaicModelData<device_type>* mosaic_model_data;
    };
    */

    // RHS data set at the start of each integration step
    struct step_data_type {
        real_type_3d_view_type kel;         // dim(n_systems, n_particles, inh4_a + 1)
        real_type_3d_view_type kg;          // dim(n_systems, n_particles, inh4_a + 1)
        real_type_2d_view_type aH2O_a;      // dim(n_systems, n_particles)
        real_type_2d_view_type Keq_ll;      // dim(n_systems, n_ll_rxns=3) 
        real_type_2d_view_type Keq_gl;      // dim(n_systems, n_gl_rxns=4)
        real_type_3d_view_type log_gamZ;    // dim(n_systems, nelectrolyte, nelectrolyte)
        real_type_2d_view_type XT_monitor;  // dim(n_systems, n_particles)
    };

    // RHS data object (used as a generic data container by functions that call RHS
    // like RHS Functor, Preconditioner, etc to size RHS scratch work view)
    struct data_type {
        kinetic_model_data_type kmcd;
        aerosol_model_data_type amcd;
        MosaicModelData<device_type> mosaic_model_data;
        ordinal_type_0d_view_type return_flag; // (0=normal, 1=recov. fail, -1=unrecov. fail)
        step_data_type step_data;
    };
    
    // TODO LATER: add a allocateData() hook called by createDeviceWorkviews

    // until RHS objects are instantiable, need to set/get data by calling userdata directly
    template <typename UserDataType>
    static data_type getData(const UserDataType& udata) {
        return data_type{
            udata.kmcd, udata.amcd, *udata.mosaic_model_data, // dereference pointer in host memory (fine since getData run on host)
            udata.return_flag,
            step_data_type{udata.mosaic_kel, udata.mosaic_kg, udata.mosaic_aH2O_a,
                            udata.mosaic_Keq_ll, udata.mosaic_Keq_gl, 
                            udata.mosaic_log_gamZ, udata.mosaic_XT_monitor}
        };
    }

    // Setup work for the RHS held fixed over each integration step (called at start
    // of doTimestep in Driver).
    // For MOSAIC, this computes the following: 
    // - kelvin terms (per system, per particle, per condensible species)
    // - mass transfer coeffs. (per system, per particle, per condensible species)
    // - thermodynamic constants Keq_ll, Keq_gl, log_gamZ (per system)
    template <typename UserDataType>
    static void computeStepData(const UserDataType& udata, const real_type_2d_view_type& y) {

        // Type aliases
        using AeroRHSFluxType = TChem::Impl::MultiphaseRHS_MOSAIC_Fluxes<real_type, device_type>;
        using MosaicType = MOSAIC<real_type, device_type>;
        using ScratchType = TChem::Scratch<real_type_1d_view_type>;
        using policy_type = typename UserDataType::policy_type;
        using member_type = typename policy_type::member_type;

        const auto n_systems = udata.n_systems;
        const auto aero_num_conc = udata.aero_num_conc;
        const auto temperature= udata.temperature;
        const auto pressure= udata.pressure;
        const auto const_tracers = udata.const_tracers;
        const auto amcd = udata.amcd;
        const auto kmcd = udata.kmcd;
        const auto n_particles_track = udata.n_particles_track;

        // NOTE: kel and kg index via mosaic's aerosol indices for SO4, NO3, and NH4,
        // however this requires including Cl since its index 2 and NH4 is index 3.
        // this means that kel and kg have to be sized by at least n_condensible_gas_species + 1,
        // (so they can't be sized to just n_condensible_gas_species or they will leave NH4 out!) 
        const auto mosaic_model_data = *udata.mosaic_model_data;
        const auto kel_batch = udata.mosaic_kel;
        const auto kg_batch = udata.mosaic_kg;
        const auto aH2O_a_batch = udata.mosaic_aH2O_a;
        const auto Keq_ll_batch = udata.mosaic_Keq_ll;
        const auto Keq_gl_batch = udata.mosaic_Keq_gl; 
        const auto log_gamZ_batch = udata.mosaic_log_gamZ;
        const auto XT_monitor = udata.mosaic_XT_monitor;

        ordinal_type n_condensible_gas_species = getNumberCondensibleGases(amcd);
        ordinal_type n_active_gas_species = getNumberActiveGases(kmcd);
        
        const ordinal_type vector_length = 1;
        policy_type policy(TChem::exec_space(), n_systems, Kokkos::AUTO(), vector_length); 

        // Size the scratch work space -- need two scratch spaces, one for team level
        // scratch and another for thread (particle) level scratch
        ordinal_type scratch_level = 1;

        const ordinal_type naer = mosaic_model_data.naer;
        const ordinal_type nelectrolyte = mosaic_model_data.nelectrolyte;
        const ordinal_type ngas_volatile = mosaic_model_data.ngas_volatile;
        const ordinal_type nsalt = mosaic_model_data.nsalt;
        const ordinal_type nanion = mosaic_model_data.nanion;
        const ordinal_type ncation = mosaic_model_data.ncation;

        // ---- Team scratch sizing ----
        // for 1d views Keq_sg, Keq_sl, Po_soa, sat_soa, MDRH_T (scalars too??)
        ordinal_type Keq_sg_size = 2; // MOSAIC_Util.hpp:50,52 (ammonium nitrate and ammonium chloride solid-gas partitioning)
        ordinal_type Keq_sl_size = mosaic_model_data.nsalt;
        ordinal_type Po_soa_size = ngas_volatile;
        ordinal_type sat_soa_size = ngas_volatile;
        ordinal_type MDRH_T_size = 63; // MOSAIC_Util.hpp:113
        ordinal_type gas_isys_size = ngas_volatile;

        ordinal_type team_scratch_work_size = Keq_sg_size + Keq_sl_size +
                                              MDRH_T_size + 4*ngas_volatile;
        const size_t team_scratch_work_bytes = ScratchType::shmem_size(team_scratch_work_size);

        // ---- Thread scratch sizing ----
        // for per-particle views local to each thread in TeamThreadRange
        // Number of thread-level scratch views per MOSAIC dimension 
        const ordinal_type n_views_naer = 5;          // aer_solid, aer_liquid, aer_total, aer_percent, store
        const ordinal_type n_views_nelectrolyte = 12; // electrolyte_{solid,liquid,total}, epercent_{solid,liquid,total},
                                                      // eleliquid, molalities, xmol, log_gam, gam, activity
        const ordinal_type n_views_ngas_volatile = 6; // gas, total_species, kel_volatile, kg_volatile, Dg, freepath
        const ordinal_type n_views_nsalt = 12;        // jsalt_present, hsalt, phi_salt, phi_salt_old, phi_bar, alpha_salt,
                                                      // sat_ratio, flux_sl, frac_salt_solid, frac_salt_liq, tau_p, tau_d
        const ordinal_type n_views_nanion = 4;        // na, xeq_a, na_Ma, ma
        const ordinal_type n_views_ncation = 4;       // nc, xeq_c, nc_Mc, mc_view
        ordinal_type thread_scratch_work_size =
              n_views_naer          * mosaic_model_data.naer
            + n_views_nelectrolyte  * mosaic_model_data.nelectrolyte
            + n_views_ngas_volatile * mosaic_model_data.ngas_volatile
            + n_views_nsalt         * mosaic_model_data.nsalt
            + n_views_nanion        * mosaic_model_data.nanion
            + n_views_ncation       * mosaic_model_data.ncation;
        // each thread works on 1 particle; if policy did not use vector length 1 then would
        // need to size thread scratch work differently
        const size_t thread_scratch_work_bytes = ScratchType::shmem_size(thread_scratch_work_size);

        // set scratch for each team and thread
        policy.set_scratch_size(scratch_level, 
                                Kokkos::PerTeam(team_scratch_work_bytes),
                                Kokkos::PerThread(thread_scratch_work_bytes));

        // loop over systems 
        Kokkos::parallel_for("MultiphaseRHS_MOSAIC::computeStepData", policy, 
            KOKKOS_LAMBDA(const member_type& member){

            const ordinal_type i_sys = member.league_rank();

            // system level subviews
            real_type_1d_view_type y_isys = Kokkos::subview(y, i_sys, Kokkos::ALL());
            real_type_1d_view_type num_conc_isys = Kokkos::subview(aero_num_conc, i_sys, 
                                                                    Kokkos::ALL());
            real_type_2d_view_type kel_isys = Kokkos::subview(kel_batch, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
            real_type_2d_view_type kg_isys = Kokkos::subview(kg_batch, i_sys, 
                                                            Kokkos::ALL(), Kokkos::ALL());
            real_type_1d_view_type aH2O_a_isys = Kokkos::subview(aH2O_a_batch, i_sys, 
                                                            Kokkos::ALL());
            real_type_1d_view_type Keq_ll_isys = Kokkos::subview(Keq_ll_batch, i_sys, 
                                                            Kokkos::ALL());
            real_type_1d_view_type Keq_gl_isys = Kokkos::subview(Keq_gl_batch, i_sys, 
                                                            Kokkos::ALL());
            real_type_2d_view_type log_gamZ_isys = Kokkos::subview(log_gamZ_batch, i_sys, 
                                                            Kokkos::ALL(), Kokkos::ALL());
            real_type_1d_view_type XT_monitor_isys = Kokkos::subview(XT_monitor, i_sys, 
                                                            Kokkos::ALL());

            const ordinal_type n_part_isys =
                (n_particles_track.span() == 0 || n_particles_track(i_sys) < 0) 
                ? amcd.nParticles : n_particles_track(i_sys);

            // real type env condition at isys
            real_type T_K = temperature(i_sys);
            real_type P_Pa = pressure(i_sys);
            real_type P_atm = P_Pa / 101325.0; // convert from Pa to atm
            // TODO get water from const tracers -> convert to RH 
            real_type RH_pc = 80; // NOTE just hard coding for now....
            real_type aH2O = RH_pc/100;

            // Set team level scratch 
            ScratchType team_work(member.team_scratch(scratch_level), team_scratch_work_size);
            auto team_wptr = team_work.data();
            // carve out all the team scratch memory views
            auto Keq_sg = real_type_1d_view_type(team_wptr, Keq_sg_size);
            team_wptr += Keq_sg_size;
            auto Keq_sl = real_type_1d_view_type(team_wptr, Keq_sl_size);
            team_wptr += Keq_sl_size;
            auto Po_soa = real_type_1d_view_type(team_wptr, Po_soa_size);
            team_wptr += Po_soa_size;
            auto sat_soa = real_type_1d_view_type(team_wptr, sat_soa_size);
            team_wptr += sat_soa_size;
            auto MDRH_T = real_type_1d_view_type(team_wptr, MDRH_T_size);
            team_wptr += MDRH_T_size;
            auto gas_isys = real_type_1d_view_type(team_wptr, ngas_volatile);
            team_wptr += gas_isys_size;
            auto gas_buffer = real_type_1d_view_type(team_wptr, ngas_volatile);
            team_wptr += gas_isys_size;

            real_type Kp_nh3;
            real_type Kp_nh4no3;
            real_type Kp_nh4cl;
            real_type Kp_nh4no3_0;
            real_type Kp_nh4cl_0;
            real_type sigma_water;

            // sigma_water is the only of the scalar parameters which is used
            // later on by aerosol_phase_state, so it needs to see the updated 
            // value of sigma_water after update_thermodynamic_constants. To
            // ensure that the updated value held by the single thread that does 
            // work is assigned to the global sigma_water variable, we need a
            // broadcast overload to update the shared variable value.
            Kokkos::single(Kokkos::PerTeam(member), [&](real_type& s_water) { 
            
                MosaicType::update_thermodynamic_constants(mosaic_model_data,
                                                            T_K, 
                                                            aH2O, 
                                                            log_gamZ_isys,
                                                            Keq_gl_isys,
                                                            Keq_ll_isys,
                                                            Kp_nh3,
                                                            Kp_nh4no3,
                                                            Kp_nh4cl,
                                                            Keq_sg,
                                                            Keq_sl, 
                                                            Po_soa, 
                                                            sat_soa,
                                                            s_water,
                                                            MDRH_T,
                                                            Kp_nh4no3_0,
                                                            Kp_nh4cl_0); 

                // convert TChem gas (ppm) units to MOSAIC (nmol/m^3) and fill system-level
                // gas view
                AeroRHSFluxType::tchem_to_mosaic_gases(P_Pa, T_K, y_isys, gas_isys, 
                                            mosaic_model_data);
                for (int i_gas = 0; i_gas < ngas_volatile; i_gas++) {
                    gas_buffer(i_gas) = 0.0;
                }

            }, sigma_water); 
            member.team_barrier();

            // NOTE: Give each **Kokkos thread** a particle
            Kokkos::parallel_for(Kokkos::TeamThreadRange(member, n_part_isys), [&] 
            (const ordinal_type& i_part){

                // particle level subviews
                real_type_1d_view_type kel_isys_ipart = Kokkos::subview(
                                                        kel_isys, i_part, Kokkos::ALL());
                real_type_1d_view_type kg_isys_ipart = Kokkos::subview(
                                                        kg_isys, i_part, Kokkos::ALL());
                real_type aH2O_a_isys_ipart;
                // convert # m^-3 to # cm^-3
                real_type num_a = num_conc_isys(i_part)*PER_CUBIC_M_TO_PER_CUBIC_CM;

                // Set thread-level (per-particle) scratch views
                ScratchType thread_work(member.thread_scratch(scratch_level), thread_scratch_work_size);
                auto thread_wptr = thread_work.data();

                // aerosol species dim(naer)
                auto aer_solid = real_type_1d_view_type(thread_wptr, naer);
                thread_wptr += naer;
                auto aer_liquid = real_type_1d_view_type(thread_wptr, naer);
                thread_wptr += naer;
                auto aer_total = real_type_1d_view_type(thread_wptr, naer);
                thread_wptr += naer;
                auto aer_percent = real_type_1d_view_type(thread_wptr, naer);
                thread_wptr += naer;
                auto store = real_type_1d_view_type(thread_wptr, naer);
                thread_wptr += naer;

                // electrolytes dim(nelectrolyte)
                auto electrolyte_solid = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto electrolyte_liquid = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto electrolyte_total = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto epercent_solid = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto epercent_liquid = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto epercent_total = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto eleliquid = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto molalities = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto xmol = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto log_gam = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto gam = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;
                auto activity = real_type_1d_view_type(thread_wptr, nelectrolyte);
                thread_wptr += nelectrolyte;

                // volatile gases dim(ngas_volatile)
                auto gas_ipart = real_type_1d_view_type(thread_wptr, ngas_volatile);
                thread_wptr += ngas_volatile;
                auto total_species = real_type_1d_view_type(thread_wptr, ngas_volatile);
                thread_wptr += ngas_volatile;
                auto kel = real_type_1d_view_type(thread_wptr, ngas_volatile);
                thread_wptr += ngas_volatile;
                auto kg = real_type_1d_view_type(thread_wptr, ngas_volatile); 
                thread_wptr += ngas_volatile;
                auto Dg = real_type_1d_view_type(thread_wptr, ngas_volatile);
                thread_wptr += ngas_volatile;
                auto freepath = real_type_1d_view_type(thread_wptr, ngas_volatile);
                thread_wptr += ngas_volatile;

                // salts dim(nsalt)
                auto jsalt_present = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto hsalt = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto phi_salt = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto phi_salt_old = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto phi_bar = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto alpha_salt = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto sat_ratio = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto flux_sl = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto frac_salt_solid = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto frac_salt_liq = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto tau_p = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;
                auto tau_d = real_type_1d_view_type(thread_wptr, nsalt);
                thread_wptr += nsalt;

                // anions (nanion)
                auto na = real_type_1d_view_type(thread_wptr, nanion);
                thread_wptr += nanion;
                auto xeq_a = real_type_1d_view_type(thread_wptr, nanion);
                thread_wptr += nanion;
                auto na_Ma = real_type_1d_view_type(thread_wptr, nanion);
                thread_wptr += nanion;
                auto ma = real_type_1d_view_type(thread_wptr, nanion);
                thread_wptr += nanion;

                // cations (ncation)
                auto nc = real_type_1d_view_type(thread_wptr, ncation);
                thread_wptr += ncation;
                auto xeq_c = real_type_1d_view_type(thread_wptr, ncation);
                thread_wptr += ncation;
                auto nc_Mc = real_type_1d_view_type(thread_wptr, ncation);
                thread_wptr += ncation;
                auto mc_view = real_type_1d_view_type(thread_wptr, ncation);
                thread_wptr += ncation;

                real_type tot_cl_in;
                real_type electrolyte_sum;
                real_type aer_sum;
                real_type water_a = 0.0;
                real_type mass_dry_a; 
                real_type vol_dry_a;
                real_type mass_wet_a; 
                real_type vol_wet_a;
                real_type dens_dry_a; 
                real_type dens_wet_a;
                real_type Dp_dry_a;   
                real_type Dp_wet_a;
                real_type area_dry_a;
                real_type area_wet_a;
                real_type growth_factor;
                real_type electrolyte_sum_solid;
                real_type electrolyte_sum_liq;
                real_type kelvin;
                //real_type num_a;
                real_type sigma_soln;
                real_type DpmV;
                real_type volume_a;
                real_type water_a_up;
                //real_type sigma_water;
                real_type jaerosolstate = mosaic_model_data.all_liquid; // init with all liquid state?
                real_type jphase; 
                real_type jhyst_leg = mosaic_model_data.jhyst_up; // TODO set from YAML

                // initialize aerosol and gas scratch views
                ordinal_type n_iterations = naer > ngas_volatile ? naer : ngas_volatile;
                for (int j = 0; j < n_iterations; j++) {
                    // Set aerosol views initially at zero (aer_total filled in 
                    // unit conversion, solid/liquid filled via aerosol_phase_state 
                    // MESA phase split)
                    if (j < naer){
                        aer_total(j) = 0.0;
                        aer_solid(j) = 0.0;
                        aer_liquid(j) = 0.0;
                    }
                    // Set a particle-level scratch for gas concentration off system-level
                    // view (need two separate copies bc gas_ipart gets modified in call 
                    // to conform_electrolytes and later need to pass the particle-level 
                    // adjustment to gas state to the system gas view)
                    if (j < ngas_volatile) {
                        gas_ipart(j) = gas_isys(j); // fill w/ gas conc in MOSAIC units
                    }
                }

                // convert TChem aerosol (kg/particle) units to MOSAIC (nmol/m^3) 
                // and fill aerosol (aer_total)
                AeroRHSFluxType::tchem_to_mosaic_particles(i_part, y_isys, 
                                        num_conc_isys, aer_total, 
                // TODO Im not crazy about having aer_solid in this call signature 
                // if it isn't getting used. Issue is that we are just filling aer_total
                // here since this is before the MESA phase splitting, but within the flux
                // call, we just work with the solid and liquid arrays (and assume all liquid)
                                        aer_solid, amcd, mosaic_model_data, 
                                        n_active_gas_species); 
                
                
                MosaicType::check_aerosol_mass(mosaic_model_data, 
                                               aer_total, 
                                               mass_dry_a, // gets set
                                               jphase, 
                                               jaerosolstate, 
                                               num_a);
                
                MosaicType::conform_electrolytes(mosaic_model_data, 
                                                mosaic_model_data.jtotal,
                                                aer_total, 
                                                aer_solid,
                // NOTE passing aer_total as aer_liquid to match ported conform_electrolytes 
                // which only reads aer_liquid when jp=jtotal at the XT call.
                                                aer_total, // <--
                                                aer_total, 
                                                gas_ipart, // modified (particle-local)
                                                store, // gets set
                                                electrolyte_total, // gets set
                                                total_species,
                                                tot_cl_in,
                                                electrolyte_sum, // gets set
                                                epercent_total, // gets set
                                                aer_sum, // gets set
                                                aer_percent // gets set
                                                );
            
                MosaicType::check_aerosol_mass(mosaic_model_data, 
                                                aer_total, 
                                                mass_dry_a, // gets set
                                                jphase, 
                                                jaerosolstate, 
                                                num_a);
                
                if (jaerosolstate == mosaic_model_data.no_aerosol) {
                    Kokkos::abort("Empty aerosol particle encountered in MultiphaseRHS_MOSAIC::ComputeStepData");
                }

                MosaicType::aerosol_phase_state(mosaic_model_data,
                                    aer_liquid, aer_solid, aer_total, // aer_liquid/aer_solid get set (MESA)
                                    electrolyte_solid, electrolyte_liquid, electrolyte_total,
                                    epercent_liquid, epercent_solid, epercent_total,
                                    Keq_sl,        
                                    Keq_ll_isys,   
                                    log_gamZ_isys, 
                                    MDRH_T,        
                                    jaerosolstate, // gets set
                                    jphase,
                                    jhyst_leg,
                                    aH2O_a_isys_ipart, // gets set (Kelvin-corrected)
                                    water_a,           // gets set
                                    mass_dry_a, vol_dry_a, mass_wet_a, vol_wet_a,
                                    growth_factor,
                                    jsalt_present, hsalt, phi_salt, phi_salt_old, phi_bar,
                                    alpha_salt, sat_ratio, flux_sl,
                                    frac_salt_solid, frac_salt_liq,
                                    eleliquid, store,
                                    na, nc, xeq_a, xeq_c, na_Ma, nc_Mc,
                                    aer_percent, molalities, xmol, ma, mc_view,
                                    log_gam, gam, activity,
                                    tau_p, tau_d,
                                    electrolyte_sum_solid, electrolyte_sum_liq, aer_sum,
                                    kelvin,
                                    kel, // gets set
                                    num_a,
                                    sigma_soln, DpmV, volume_a, water_a_up,
                                    sigma_water,
                                    T_K,
                                    RH_pc);
                if (jaerosolstate != mosaic_model_data.all_liquid) {
                    Kokkos::abort("Non-liquid aerosol particle encountered in MultiphaseRHS_MOSAIC::ComputeStepData");
                }

                aH2O_a_isys(i_part) = aH2O_a_isys_ipart; // Kelvin corrected aerosol water 
                
                MosaicType::aerosolmtc(mosaic_model_data,
                                        T_K,
                                        P_atm,
                                        jaerosolstate, 
                                        aer_total,
                                        water_a,
                                        num_a,
                                        kg, // gets set
                                        Dg, // gets set (consumed in func)
                                        freepath, // gets set (consumed in func)
                                        // below via internal call to calc_dry_n_wet_aerosol_props
                                        mass_dry_a, vol_dry_a,
                                        mass_wet_a, vol_wet_a,
                                        dens_dry_a, dens_wet_a,
                                        Dp_dry_a, Dp_wet_a,
                                        area_dry_a, area_wet_a
                                        );

                // Set XT_monitor by calculating sulfate ratio on aer_liquid
                // particles can be on either side of the sulfate ratio, but, 
                // throughout integration, they need to remain on whatever side 
                // is determined via this pre-integration XT calculation.
                real_type XT;
                MosaicType::calculate_XT(mosaic_model_data, aer_liquid, XT);
                XT_monitor_isys(i_part) = XT;

                // copy kelvin and mass transfer coefficient values for semivolatile species
                // from thread-level particle views to integration step views
                // see note about kel/kg view sizing
                const ordinal_type highest_idx_modeled_semivolgasspec = kel_batch.extent(2) - 1;
                for (int j = 0; j <= highest_idx_modeled_semivolgasspec; j++){  // loop up to inh3_g  = 3
                    kel_isys_ipart(j) = kel(j);
                    kg_isys_ipart(j) = kg(j);
                }

                // Update gas state from per-particle gas adjustment:
                // calc change in gas state relative to system level reference gas view
                for (int i_gas = 0; i_gas < ngas_volatile; i_gas++){
                    // if gas_ipart > gas_isys, species partitioned to gas; add to system gas conc
                    // if gas_ipart < gas_isys, species partitioned to aer; subtract from system gas conc
                    Kokkos::atomic_add(&gas_buffer(i_gas), gas_ipart(i_gas) - gas_isys(i_gas));
                }

                // convert mosaic aer_total to tchem and apply to the y state entry for i_part
                AeroRHSFluxType::mosaic_to_tchem_particles(i_part,
                                                           aer_total, aer_solid,
                                                           y_isys, num_conc_isys,
                                                           amcd, mosaic_model_data,
                                                           n_active_gas_species);
        
            }); // parallel_for particles
            member.team_barrier();

            // One Kokkos thread updates system y with unit-converted gas state
            Kokkos::single(Kokkos::PerTeam(member), [&]() {

                for (int i_gas = 0; i_gas < ngas_volatile; i_gas++){
                    gas_isys(i_gas) += gas_buffer(i_gas);
                }
                AeroRHSFluxType::mosaic_to_tchem_gases(P_Pa, T_K, gas_isys, 
                                                       y_isys, mosaic_model_data);
            });

        }); // parallel_for systems

    }

    // Size workspace by scratch needed for RHS calculation
    KOKKOS_INLINE_FUNCTION static
    ordinal_type getWorkSpaceSize(const data_type& rhs_data) 
    {
        using GasRHSFluxType = TChem::Impl::ReactionRatesAerosol<real_type, device_type>;
        using AeroRHSFluxType = TChem::Impl::MultiphaseRHS_MOSAIC_Fluxes<real_type, device_type>;
        ordinal_type gas_work_size = GasRHSFluxType::getWorkSpaceSize(rhs_data.kmcd);
        ordinal_type part_work_size = AeroRHSFluxType::getWorkSpaceSize(rhs_data.mosaic_model_data);
        
        // mosaic 'gas' view shared by all particles in the particle flux calculation
        ordinal_type gas_view_size = rhs_data.mosaic_model_data.ngas_volatile;

        return gas_work_size + gas_view_size + rhs_data.amcd.nParticles*part_work_size;
    }

    // until RHS is instantiable, have to pass amcd/kmcd through explicitly
    KOKKOS_INLINE_FUNCTION static
    ordinal_type getNumberCondensibleGases(const aerosol_model_data_type& amcd)
    {
        // TODO currently hardcoded, base off amcd ingest of MOSAIC yaml
        // H2SO4, HNO3, NH3
        ordinal_type n_condensible_gas_species = 3; 
        return n_condensible_gas_species;
    }

    KOKKOS_INLINE_FUNCTION static
    ordinal_type getNumberActiveGases(const kinetic_model_data_type& kmcd)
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

        if (n_particles_rhs > rhs_data.amcd.nParticles) {
        Kokkos::abort("n_particles_rhs exceeds amcd.nParticles");
        }

        ordinal_type i_sys = member.league_rank();

        real_type_2d_view_type kel_isys = Kokkos::subview(rhs_data.step_data.kel, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
        real_type_2d_view_type kg_isys = Kokkos::subview(rhs_data.step_data.kg, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
        real_type_1d_view_type aH2O_a_isys = Kokkos::subview(rhs_data.step_data.aH2O_a, i_sys, 
                                                         Kokkos::ALL());
        real_type_1d_view_type Keq_ll_isys = Kokkos::subview(rhs_data.step_data.Keq_ll, i_sys, 
                                                         Kokkos::ALL());
        real_type_1d_view_type Keq_gl_isys = Kokkos::subview(rhs_data.step_data.Keq_gl, i_sys, 
                                                         Kokkos::ALL());
        real_type_2d_view_type log_gamZ_isys = Kokkos::subview(rhs_data.step_data.log_gamZ, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
        real_type_1d_view_type XT_monitor_isys = Kokkos::subview(rhs_data.step_data.XT_monitor, i_sys, 
                                                         Kokkos::ALL());

        // set omega(rhs) to zero
        Kokkos::parallel_for(Kokkos::TeamVectorRange(member, omega.extent(0)),
        [&](const ordinal_type& i) {
            omega(i) = 0.0;
        });

        using GasRHSFluxType = TChem::Impl::ReactionRatesAerosol<real_type, device_type>;
        using AeroRHSFluxType = TChem::Impl::MultiphaseRHS_MOSAIC_Fluxes<real_type, device_type>;
        ordinal_type gas_work_size = GasRHSFluxType::getWorkSpaceSize(rhs_data.kmcd);
        // per-particle work size
        ordinal_type part_work_size = AeroRHSFluxType::getWorkSpaceSize(rhs_data.mosaic_model_data);

        // 1. update RHS of gas species
        GasRHSFluxType::team_invoke(member, t, p, state, const_X, omega, work, rhs_data.kmcd);

        // 2. update RHS of gas and aerosol species (only for tracked particles)
        
        // carve out work for gas view in flux calculation, shared by each particle
        const ordinal_type ngas_volatile = rhs_data.mosaic_model_data.ngas_volatile;
        auto temp_ptr = (real_type*)work.data();
        temp_ptr += gas_work_size;
        auto gas_mosaic = real_type_1d_view_type(temp_ptr, ngas_volatile);
        
        // convert gas species from TChem units (ppm) to MOSAIC (nmol/m^3)
        Kokkos::single(Kokkos::PerTeam(member), [&]() {
            AeroRHSFluxType::tchem_to_mosaic_gases(p, t, state, gas_mosaic, 
                                                rhs_data.mosaic_model_data);
        });
        member.team_barrier();

        ordinal_type n_active_gas_species = getNumberActiveGases(rhs_data.kmcd);
        Kokkos::parallel_for(Kokkos::TeamVectorRange(member, n_particles_rhs),
        [&](const ordinal_type& i_part) {
            
            real_type_1d_view_type kel_isys_ipart = Kokkos::subview(kel_isys, i_part, Kokkos::ALL());
            real_type_1d_view_type kg_isys_ipart = Kokkos::subview(kg_isys, i_part, Kokkos::ALL());
            real_type aH2O_a_isys_ipart = aH2O_a_isys(i_part);
            real_type XT_monitor_isys_ipart = XT_monitor_isys(i_part);

            // To avoid race in multiple particles assigning to same memory chunk and 
            // avoid writing to scratch for gas work, offset particle work ptr accordingly
            auto w_ptr = (real_type*)work.data();
            w_ptr += gas_work_size + ngas_volatile + i_part*part_work_size;
            auto particle_work = real_type_1d_view_type(w_ptr, part_work_size);
        
            AeroRHSFluxType::team_invoke(member, 
                                        i_part, 
                                        t,
                                        p,
                                        number_conc,
                                        state,
                                        omega,
                                        gas_mosaic, 
                                        particle_work,
                                        n_active_gas_species,
                                        rhs_data.kmcd,
                                        rhs_data.amcd,
                                        rhs_data.mosaic_model_data,
                                        rhs_data.return_flag,
                                        kel_isys_ipart, 
                                        kg_isys_ipart,
                                        Keq_ll_isys, 
                                        Keq_gl_isys,
                                        log_gamZ_isys,
                                        aH2O_a_isys_ipart, 
                                        XT_monitor_isys_ipart);
        });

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
        
        if (n_particles_rhs > rhs_data.amcd.nParticles) {
            Kokkos::abort("n_particles_rhs exceeds amcd.nParticles");
        }

        // set omega(rhs) to zero
        Kokkos::parallel_for(Kokkos::TeamVectorRange(member, omega.extent(0)),
        [&](const ordinal_type& i) {
            omega(i) = 0.0;
        });

        using GasRHSFluxType = TChem::Impl::ReactionRatesAerosol<real_type, device_type>;
        
        // Update RHS of gas species
        GasRHSFluxType::team_invoke(member, t, p, state, const_X, omega, work, rhs_data.kmcd);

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
                    const real_type_1d_view_type& work,
                    const data_type& rhs_data,
                    const ordinal_type n_particles_rhs
                    )
    {   

        if (n_particles_rhs > rhs_data.amcd.nParticles) {
            Kokkos::abort("n_particles_rhs exceeds amcd.nParticles");
        }

        ordinal_type i_sys = member.league_rank();

        // subview integration step data to system level
        real_type_2d_view_type kel_isys = Kokkos::subview(rhs_data.step_data.kel, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
        real_type_2d_view_type kg_isys = Kokkos::subview(rhs_data.step_data.kg, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
        real_type_1d_view_type aH2O_a_isys = Kokkos::subview(rhs_data.step_data.aH2O_a, i_sys, 
                                                         Kokkos::ALL());
        real_type_1d_view_type Keq_ll_isys = Kokkos::subview(rhs_data.step_data.Keq_ll, i_sys, 
                                                         Kokkos::ALL());
        real_type_1d_view_type Keq_gl_isys = Kokkos::subview(rhs_data.step_data.Keq_gl, i_sys, 
                                                         Kokkos::ALL());
        real_type_2d_view_type log_gamZ_isys = Kokkos::subview(rhs_data.step_data.log_gamZ, i_sys, 
                                                         Kokkos::ALL(), Kokkos::ALL());
        real_type_1d_view_type XT_monitor_isys = Kokkos::subview(rhs_data.step_data.XT_monitor, i_sys, 
                                                         Kokkos::ALL());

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

        // I'm thinking maybe its easier to pass through the same work array that gets passed
        // to other RHS calls, so still need to account for gas work sizing/
        // Alternatively, could size scratch work view for just particle work in the function
        // that calls the team invoke, but more work to implement.

        using GasRHSFluxType = TChem::Impl::ReactionRatesAerosol<real_type, device_type>;
        using AeroRHSFluxType = TChem::Impl::MultiphaseRHS_MOSAIC_Fluxes<real_type, device_type>;
        ordinal_type gas_work_size = GasRHSFluxType::getWorkSpaceSize(rhs_data.kmcd);
        // per-particle work size
        ordinal_type part_work_size = AeroRHSFluxType::getWorkSpaceSize(rhs_data.mosaic_model_data);

        // Update RHS of gas and aerosol species (only for tracked particles)
        
        // carve out work for gas view in flux calculation, shared by each particle
        const ordinal_type ngas_volatile = rhs_data.mosaic_model_data.ngas_volatile;
        auto temp_ptr = (real_type*)work.data();
        temp_ptr += gas_work_size;
        auto gas_mosaic = real_type_1d_view_type(temp_ptr, ngas_volatile);
        
        Kokkos::single(Kokkos::PerTeam(member), [&]() {
            // convert gas species from TChem units (ppm) to MOSAIC (nmol/m^3)
            AeroRHSFluxType::tchem_to_mosaic_gases(p, t, state, gas_mosaic, 
                                                rhs_data.mosaic_model_data);
        });
        member.team_barrier();

        ordinal_type n_active_gas_species = getNumberActiveGases(rhs_data.kmcd);

        Kokkos::parallel_for(Kokkos::TeamVectorRange(member, n_particles_rhs),
        [&](const ordinal_type& i_part) {
            
            real_type_1d_view_type kel_isys_ipart = Kokkos::subview(kel_isys, i_part, Kokkos::ALL());
            real_type_1d_view_type kg_isys_ipart = Kokkos::subview(kg_isys, i_part, Kokkos::ALL());
            real_type aH2O_a_isys_ipart = aH2O_a_isys(i_part);
            real_type XT_monitor_isys_ipart = XT_monitor_isys(i_part);

            // To avoid race in multiple particles assigning to same memory chunk and 
            // avoid writing to scratch for gas work, offset particle work ptr accordingly
            auto w_ptr = (real_type*)work.data();
            w_ptr += gas_work_size + ngas_volatile + i_part*part_work_size;
            auto particle_work = real_type_1d_view_type(w_ptr, part_work_size);
        
            AeroRHSFluxType::team_invoke_per_particle_gas_contrib(
                member, i_part, t, p, number_conc, state,
                particle_tendency, gas_tendency_contrib, // omega for particles, gas 
                gas_mosaic, particle_work, n_active_gas_species,
                rhs_data.kmcd, rhs_data.amcd, rhs_data.mosaic_model_data, rhs_data.return_flag, // model data
                kel_isys_ipart, kg_isys_ipart, Keq_ll_isys, Keq_gl_isys, log_gamZ_isys, // work views
                aH2O_a_isys_ipart, XT_monitor_isys_ipart); // scalars
        });

    }
};

} // namespace Impl
} // namespace TChem

#endif