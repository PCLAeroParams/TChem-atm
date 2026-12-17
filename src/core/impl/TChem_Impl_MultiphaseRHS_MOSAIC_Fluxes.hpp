#ifndef __TCHEM_IMPL_MULTIPHASERHS_MOSAIC_FLUXES_HPP__
#define __TCHEM_IMPL_MULTIPHASERHS_MOSAIC_FLUXES_HPP__

//#include "TChem_Util.hpp"
//#include "TChem_ReactionTypes.hpp"
#include "TChem_Impl_SingleParticleUtils.hpp"
#include "TChem_Impl_MOSAIC.hpp"

/// Conversion from mols to nmols
#define MOL_TO_NMOL 1.0e9
/// Conversion from #/m^3 to #/cm^3
#define PER_CUBIC_M_TO_PER_CUBIC_CM 1.0e-6


namespace TChem {
namespace Impl {

template<typename ValueType, typename DeviceType>
struct MultiphaseRHS_MOSAIC_Fluxes {

    using value_type = ValueType;
    using device_type = DeviceType;
    using scalar_type = typename ats<value_type>::scalar_type;
    using real_type = scalar_type;
    using real_type_1d_view_type = Tines::value_type_1d_view<real_type,device_type>;
    using real_type_2d_view_type = Tines::value_type_2d_view<real_type,device_type>;
    using ordinal_type_0d_view_type = Tines::value_type_0d_view<ordinal_type, device_type>;
    using aerosol_model_data_type = AerosolModel_ConstData<device_type>;
    using kinetic_model_data_type = KineticModelNCAR_ConstData<device_type>;


    KOKKOS_INLINE_FUNCTION 
    static ordinal_type getWorkSpaceSize(
        const MosaicModelData<DeviceType>& mosaic_model_data)
    {   
        // TODO adequately size the scratch needed for RHS calculation
        const ordinal_type n_views_naer = 5;          
        const ordinal_type n_views_nelectrolyte = 9; 
        const ordinal_type n_views_ngas_volatile = 1;
        const ordinal_type n_views_nsalt = 0;        
        const ordinal_type n_views_nanion = 4;       
        const ordinal_type n_views_ncation = 4;  

        ordinal_type particle_work_size =
              n_views_naer          * mosaic_model_data.naer
            + n_views_nelectrolyte  * mosaic_model_data.nelectrolyte
            + n_views_ngas_volatile * mosaic_model_data.ngas_volatile
            + n_views_nsalt         * mosaic_model_data.nsalt
            + n_views_nanion        * mosaic_model_data.nanion
            + n_views_ncation       * mosaic_model_data.ncation;

        return particle_work_size;
    }

    // evaluate gas-particle flux for particle i_part in system i_sys
    template<typename MemberType>
    KOKKOS_INLINE_FUNCTION static
    void team_invoke(const MemberType& member,
                    const ordinal_type i_part,
                    const real_type& t,
                    const real_type& p,
                    const real_type_1d_view_type& num_conc,
                    const real_type_1d_view_type& state,
                    const real_type_1d_view_type& omega,
                    const real_type_1d_view_type& gas,
                    const real_type_1d_view_type& work,
                    const ordinal_type& n_active_gas_species, // just passing this in right now to avoid circular import if calculating # active gas species inside flux team invoke via RHSType::getNumberActiveGases 
                    // passing in model data and step data members rather than
                    // the data_type itself since its easier to run the flux module
                    // in a standalone test
                    const kinetic_model_data_type& kmcd,
                    const aerosol_model_data_type& amcd,
                    const MosaicModelData<DeviceType>& mosaic_model_data,
                    const ordinal_type_0d_view_type& return_flag,
                    const real_type_1d_view_type& kel,
                    const real_type_1d_view_type& kg,
                    const real_type_1d_view_type& Keq_ll,
                    const real_type_1d_view_type& Keq_gl,
                    const real_type_2d_view_type& log_gamZ,
                    real_type& aH2O_a,
                    real_type& XT)
    {
        
        // scratch for aer_liquid, aer_solid, gas
        const ordinal_type naer = mosaic_model_data.naer;
        const ordinal_type ngas_volatile = mosaic_model_data.ngas_volatile;
        
        // Views for aerosol composition at particle i
        auto w_ptr = (real_type*)work.data();
        auto aer_liquid = real_type_1d_view_type(w_ptr, naer);
        w_ptr += naer;
        auto aer_solid = real_type_1d_view_type(w_ptr, naer);
        w_ptr += naer;
        
        // convert aerosol units for particle i
        tchem_to_mosaic_particles(i_part, state, num_conc, aer_liquid, aer_solid, amcd, 
            mosaic_model_data, n_active_gas_species);
        
        // Views for fluxes
        auto gas_flux = real_type_1d_view_type(w_ptr, ngas_volatile);
        w_ptr += ngas_volatile;
        auto particle_flux = real_type_1d_view_type(w_ptr, naer);
        w_ptr += naer;

        // zero the flux views
        ordinal_type n_iterations = naer > ngas_volatile ? naer : ngas_volatile;
        for (int j = 0; j < n_iterations; j++) {
            if (j < naer){
                particle_flux(j) = 0.0;        
            }
            if (j < ngas_volatile) {
                gas_flux(j) = 0.0;
            }
        }
        
        // calculate fluxes
        MultiphaseRHS_MOSAIC_Fluxes::compute_net_transfer_rate(
            member, 
            i_part,
            gas,
            aer_liquid,
            aer_solid,
            gas_flux,
            particle_flux,
            mosaic_model_data, kel, kg, Keq_ll, Keq_gl, log_gamZ, // rhs_data views
            aH2O_a, XT, // rhs_data scalars
            w_ptr, // pass w_ptr on and carve up views inside?
            return_flag
        ); 

        // convert flux units MOSAIC -> TChem 
        // gases (nmol m^-3 s^-1 -> ppm s^-1), particles (nmol m^-3 s^-1 -> kg particle^-1 s^-1)
        // (in place to avoid needing two additional scratch views)
        // maybe put t before p in unit conversion helpers to match ordering in other function args involving temp and press?
        mosaic_to_tchem_gas_fluxes(p, t, gas_flux, mosaic_model_data); 
        mosaic_to_tchem_particle_fluxes(i_part, particle_flux, num_conc, amcd,
                                        mosaic_model_data);

        // update omega (note atomic not needed for particles!!)
        ordinal_type highest_idx_modeled_gasspec = 3;
        for (int i_gas = 0; i_gas <= highest_idx_modeled_gasspec; i_gas++) {
            ordinal_type i_gas_tchem = i_gas;
            ordinal_type i_gas_mosaic = i_gas;

            // Skip over HCl
            if (i_gas == 2){
                continue;
            }
            if (i_gas > 2){
                i_gas_tchem -= 1;
            }
            Kokkos::atomic_add(&omega(i_gas_tchem), gas_flux(i_gas_mosaic));
        }
        ordinal_type highest_idx_modeled_semivol = 3;                                    
        for (int i_spec = 0; i_spec <= highest_idx_modeled_semivol; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            ordinal_type i_spec_mosaic = i_spec;

            // skip over Cl
            if (i_spec == 2){
                continue;
            } if (i_spec > 2){
                i_spec_tchem -= 1; // bring index down by 1 so don't need empty slot for Cl in state
                // note that i_spec_mosaic doesnt change to ensure proper indexing with mosaic views
            }
            ordinal_type part_spec_idx = n_active_gas_species + i_part*amcd.nSpec + i_spec_tchem;
            omega(part_spec_idx) = particle_flux(i_spec_mosaic);
        }

    }

    template<typename MemberType>
    KOKKOS_INLINE_FUNCTION static
    void team_invoke_per_particle_gas_contrib(const MemberType& member,
                    const ordinal_type i_part,
                    const real_type& t,
                    const real_type& p,
                    const real_type_1d_view_type& num_conc,
                    const real_type_1d_view_type& state,
                    const real_type_1d_view_type& particle_tendency,
                    const real_type_2d_view_type& gas_tendency_contrib,
                    const real_type_1d_view_type& gas,
                    const real_type_1d_view_type& work,
                    const ordinal_type& n_active_gas_species, // just passing this in right now to avoid circular import if calculating # active gas species inside flux team invoke via RHSType::getNumberActiveGases 
                    // passing in model data and step data members rather than
                    // the data_type itself since its easier to run the flux module
                    // in a standalone test
                    const kinetic_model_data_type& kmcd,
                    const aerosol_model_data_type& amcd,
                    const MosaicModelData<DeviceType>& mosaic_model_data,
                    const ordinal_type_0d_view_type& return_flag,
                    const real_type_1d_view_type& kel,
                    const real_type_1d_view_type& kg,
                    const real_type_1d_view_type& Keq_ll,
                    const real_type_1d_view_type& Keq_gl,
                    const real_type_2d_view_type& log_gamZ,
                    real_type& aH2O_a,
                    real_type& XT)
    {
        
        // scratch for aer_liquid, aer_solid, gas
        const ordinal_type naer = mosaic_model_data.naer;
        const ordinal_type ngas_volatile = mosaic_model_data.ngas_volatile;
        
        // Views for aerosol composition at particle i
        auto w_ptr = (real_type*)work.data();
        auto aer_liquid = real_type_1d_view_type(w_ptr, naer);
        w_ptr += naer;
        auto aer_solid = real_type_1d_view_type(w_ptr, naer);
        w_ptr += naer;
        
        // convert aerosol units for particle i
        tchem_to_mosaic_particles(i_part, state, num_conc, aer_liquid, aer_solid, amcd, 
            mosaic_model_data, n_active_gas_species);
        
        // Views for fluxes
        auto gas_flux = real_type_1d_view_type(w_ptr, ngas_volatile);
        w_ptr += ngas_volatile;
        auto particle_flux = real_type_1d_view_type(w_ptr, naer);
        w_ptr += naer;

        // zero the flux views
        ordinal_type n_iterations = naer > ngas_volatile ? naer : ngas_volatile;
        for (int j = 0; j < n_iterations; j++) {
            if (j < naer){
                particle_flux(j) = 0.0;        
            }
            if (j < ngas_volatile) {
                gas_flux(j) = 0.0;
            }
        }
        
        // calculate fluxes
        MultiphaseRHS_MOSAIC_Fluxes::compute_net_transfer_rate(
            member, 
            i_part,
            gas,
            aer_liquid,
            aer_solid,
            gas_flux,
            particle_flux,
            mosaic_model_data, kel, kg, Keq_ll, Keq_gl, log_gamZ, // rhs_data views
            aH2O_a, XT, // rhs_data scalars
            w_ptr, // pass w_ptr on and carve up views inside?
            return_flag
        ); 

        // convert flux units MOSAIC -> TChem 
        // gases (nmol m^-3 s^-1 -> ppm s^-1), particles (nmol m^-3 s^-1 -> kg particle^-1 s^-1)
        // (in place to avoid needing two additional scratch views)
        // maybe put t before p in unit conversion helpers to match ordering in other function args involving temp and press?
        mosaic_to_tchem_gas_fluxes(p, t, gas_flux, mosaic_model_data); 
        mosaic_to_tchem_particle_fluxes(i_part, particle_flux, num_conc, amcd,
                                        mosaic_model_data);

        // update gas tendency, **split by particle and gas species**
        ordinal_type highest_idx_modeled_gasspec = 3;
        for (int i_gas = 0; i_gas <= highest_idx_modeled_gasspec; i_gas++) {
            ordinal_type i_gas_tchem = i_gas;
            ordinal_type i_gas_mosaic = i_gas;

            // Skip over HCl
            if (i_gas == 2){
                continue;
            }
            if (i_gas > 2){
                i_gas_tchem -= 1;
            }
            Kokkos::atomic_add(&gas_tendency_contrib(i_part, i_gas_tchem), gas_flux(i_gas_mosaic));
        }
        ordinal_type highest_idx_modeled_semivol = 3;                                    
        for (int i_spec = 0; i_spec <= highest_idx_modeled_semivol; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            ordinal_type i_spec_mosaic = i_spec;

            // skip over Cl
            if (i_spec == 2){
                continue;
            } if (i_spec > 2){
                i_spec_tchem -= 1; // bring index down by 1 so don't need empty slot for Cl in state
                // note that i_spec_mosaic doesnt change to ensure proper indexing with mosaic views
            }
            ordinal_type part_spec_idx = n_active_gas_species + i_part*amcd.nSpec + i_spec_tchem;
            particle_tendency(part_spec_idx) = particle_flux(i_spec_mosaic); //thread safe without atomic
        }

    }


    template<typename MemberType>
    KOKKOS_INLINE_FUNCTION static
    void compute_net_transfer_rate(const MemberType& member,
                                   const ordinal_type i_part,
                                   const real_type_1d_view_type& gas,
                                   const real_type_1d_view_type& aer_liquid,
                                   const real_type_1d_view_type& aer_solid, // probably just dummy if no solid phase
                                   const real_type_1d_view_type& gas_flux,
                                   const real_type_1d_view_type& particle_flux,
                                   const MosaicModelData<DeviceType>& mosaic_model_data,
                                   const real_type_1d_view_type& kel,
                                   const real_type_1d_view_type& kg,
                                   const real_type_1d_view_type& Keq_ll,
                                   const real_type_1d_view_type& Keq_gl,
                                   const real_type_2d_view_type& log_gamZ,
                                   real_type& aH2O_a,
                                   real_type& XT,
                                   real_type* w_ptr, 
                                   const ordinal_type_0d_view_type& return_flag) {
            
            // Wet fluxes (ignore dry)

            const ordinal_type naer = mosaic_model_data.naer;
            const ordinal_type nelectrolyte = mosaic_model_data.nelectrolyte;
            //const ordinal_type ngas_volatile = mosaic_model_data.ngas_volatile;
            //const ordinal_type nsalt = mosaic_model_data.nsalt;
            const ordinal_type nanion = mosaic_model_data.nanion;
            const ordinal_type ncation = mosaic_model_data.ncation;

            // aerosol species dim(naer)
            auto aer_percent = real_type_1d_view_type(w_ptr, naer);
            w_ptr += naer;
            auto store = real_type_1d_view_type(w_ptr, naer);
            w_ptr += naer;

            // electrolytes dim(nelectrolyte)
            auto electrolyte_solid = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto electrolyte_liquid = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto electrolyte_total = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            //auto electrolyte_curr = real_type_1d_view_type(w_ptr, nelectrolyte);
            //w_ptr += nelectrolyte;
            //auto epercent= real_type_1d_view_type(w_ptr, nelectrolyte);
            //w_ptr += nelectrolyte;
            auto molalities = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto xmol = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto log_gam = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto gam = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto activity = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;
            auto epercent_liquid = real_type_1d_view_type(w_ptr, nelectrolyte);
            w_ptr += nelectrolyte;

            // anions (nanion)
            auto na = real_type_1d_view_type(w_ptr, nanion);
            w_ptr += nanion;
            auto xeq_a = real_type_1d_view_type(w_ptr, nanion);
            w_ptr += nanion;
            auto na_Ma = real_type_1d_view_type(w_ptr, nanion);
            w_ptr += nanion;
            auto ma = real_type_1d_view_type(w_ptr, nanion);
            w_ptr += nanion;

            // cations (ncation)
            auto nc = real_type_1d_view_type(w_ptr, ncation);
            w_ptr += ncation;
            auto xeq_c = real_type_1d_view_type(w_ptr, ncation);
            w_ptr += ncation;
            auto nc_Mc = real_type_1d_view_type(w_ptr, ncation);
            w_ptr += ncation;
            auto mc = real_type_1d_view_type(w_ptr, ncation);
            w_ptr += ncation;

            real_type input_XT = XT; // Sulfate ratio determined in computeStepData
            real_type electrolyte_sum_liq;
            real_type aer_sum;
            real_type water_a;
            real_type gam_ratio;
            real_type jaerosolstate = mosaic_model_data.all_liquid; // assume all particles liquid
            real_type jphase;
            real_type jhyst_leg = mosaic_model_data.jhyst_up; // TODO set off YAML 
                                    
            // Zero electrolyte arrays
            for (int i = 0; i < nelectrolyte; i++) {
                electrolyte_solid(i) = 0.0;
                electrolyte_liquid(i) = 0.0;
            }

            MOSAIC<ValueType, DeviceType>::ions_to_electrolytes(
                         mosaic_model_data, 
                         mosaic_model_data.jliquid,
                         aer_liquid, // (aer_curr) inout, *consumed by compute_activites*
                         aer_solid, // inout
                         aer_liquid, // inout
                         aer_liquid, // out, work [aer_total, NOT USED, passing aer_liquid as placeholder]
                         store, // out, work
                         electrolyte_liquid, // out, *consumed by compute_activites*
                         electrolyte_solid,  // out, work
                         electrolyte_liquid, // out, work
                         na, // out, work
                         nc, // out, work
                         xeq_a, // out, work
                         xeq_c, // out, work
                         na_Ma, // out, work 
                         nc_Mc, // out, work
                         electrolyte_sum_liq, // out, work
                         epercent_liquid, // out, work
                         aer_sum, // out, work
                         aer_percent, // out, work
                         XT // out, work (although use in diagnostic check below to ensure sulfate regime remains fixed)
            );

            // Sulfate ratio check: 
            // We have to require that each particle stays on one side of the ratio 
            // over the whole integration step to avoid discontinuties in RHS and 
            // Jacobian-free linear solver difference quotient
            value_type XT_threshold = 1.9999;

            // compute activities uses a threshold of 2.0 while ions_to_electrolytes uses 1.9999
            if ((XT > XT_threshold) && (XT < 2.0)) {
                Kokkos::printf("[compute_net_transfer_rate] WARNING: XT inconsistently defined (1.9999 < XT < 2.0)\n");
                //Kokkos::abort("Inconsistent definition of sulfate ratio (1.9999 < XT < 2.0)");
                Kokkos::atomic_store(&return_flag(), 1);
            }

            if ((XT < XT_threshold) && (XT >= 0.0)) { // sulfate rich (acidity caused by excess H2S04)
                if ((input_XT >= XT_threshold) || (input_XT < 0.0)) { // if was poor now rich
                    Kokkos::printf("[compute_net_transfer_rate] WARNING: Sulfate regime switched from sulfate poor to sulfate rich\n");
                    //Kokkos::abort("Sulfate regime switched from sulfate poor to sulfate rich");
                    Kokkos::atomic_store(&return_flag(), 1);
                }
            }
            else { // sulfate poor (XT >= XT_threshold or < 0.0), acidity caused by HNO3 (or HCl if it were modeled)
                if ((input_XT < XT_threshold) && (input_XT >= 0.0)) { // if was rich now poor
                    Kokkos::printf("[compute_net_transfer_rate] WARNING: Sulfate regime switched from sulfate rich to sulfate poor\n");
                    //Kokkos::abort("Sulfate regime switched from sulfate rich to sulfate poor");
                    Kokkos::atomic_store(&return_flag(), 1);
                }
            }
            
            MOSAIC<ValueType, DeviceType>::compute_activities(
                       mosaic_model_data, 
                       molalities, // out, work
                       xmol, // out, work
                       aer_liquid, // in, via ions_to_electrolytes
                       ma, // out, work
                       mc, // out, used in sfc_a calc
                       Keq_ll, // in
                       electrolyte_solid, // in, via ions_to_electrolytes
                       electrolyte_liquid, // in, via ions_to_electrolytes
                       electrolyte_total, // not used
                       log_gam, // out, work
                       log_gamZ, // in, via rhs_system_step_data
                       gam, // out, work
                       activity, // out, used in sfc_a calc
                       jaerosolstate, 
                       jphase, 
                       jhyst_leg, // in, set in rhs_system_step_data.amcd off YAML spec
                       aH2O_a,  // in, via rhs_system_step_data
                       water_a, // out 
                       gam_ratio // out, used in sfc_a calc
            );

            // check phase (0=no_zerosol, 1=all_solid, 2=all_liquid; 3=mixed; expect **always** liquid)
            if (jaerosolstate != mosaic_model_data.all_liquid) {
                Kokkos::abort("Particle phase no longer all liquid");
            }

            // ---------- compute fluxes for H2SO4, HNO3, and NH3 --------------
            // Ignoring CaCO3, HCl here

            // gas indices
            ordinal_type ih2so4_g = mosaic_model_data.ih2so4_g;
            ordinal_type ihno3_g = mosaic_model_data.ihno3_g;
            ordinal_type inh3_g = mosaic_model_data.inh3_g;

            // aerosol indices
            ordinal_type iso4_a = mosaic_model_data.iso4_a;
            ordinal_type ino3_a = mosaic_model_data.ino3_a;
            ordinal_type inh4_a = mosaic_model_data.inh4_a;

            // electrolyte indices
            ordinal_type jhno3 = mosaic_model_data.jhno3;

            // cation indices
            ordinal_type jc_nh4 = mosaic_model_data.jc_nh4;
            ordinal_type jc_h = mosaic_model_data.jc_h;

            if (gas(ih2so4_g) > 1.e-14) {
                particle_flux(iso4_a) = kg(ih2so4_g)*gas(ih2so4_g);
                gas_flux(ih2so4_g) = -1*particle_flux(iso4_a);
            }
                
            real_type sfc_a_nh3_g = kel(inh3_g)*gam_ratio*mc(jc_nh4)*Keq_ll(2) / 
                (mc(jc_h)*Keq_ll(1)*Keq_gl(1));  

            real_type sfc_a_hno3_g = kel(ihno3_g)*activity(jhno3) / Keq_gl(2); 

            real_type df_gas_nh3_g = gas(inh3_g) - sfc_a_nh3_g;
            real_type df_gas_hno3_g = gas(ihno3_g) - sfc_a_hno3_g;

            particle_flux(inh4_a) = kg(inh3_g)*df_gas_nh3_g;
            particle_flux(ino3_a) = kg(ihno3_g)*df_gas_hno3_g;

            gas_flux(inh3_g) = -1*particle_flux(inh4_a);
            gas_flux(ihno3_g) = -1*particle_flux(ino3_a);

            /* FORTRAN (for reference)
            
            if(gas(ih2so4_g) .gt. 1.e-14)then
                flux_l(ih2so4_g,ibin) = kg(ih2so4_g,ibin)*gas(ih2so4_g)
            endif

            sfc_a(inh3_g) = kel(inh3_g,ibin)*   &
                        gam_ratio(ibin)*mc(jc_nh4,ibin)*Keq_ll(3)/   &
                        (mc(jc_h,ibin)*Keq_ll(2)*Keq_gl(2))

            sfc_a(ihno3_g) = kel(ihno3_g,ibin)*activity(jhno3,ibin)/   &
                            Keq_gl(3)
            */
            
            // compute driving forces, fluxes
            /*
            df_gas(inh3_g,ibin) = gas(inh3_g) - sfc_a(inh3_g)
            df_gas(ihno3_g,ibin)= gas(ihno3_g)- sfc_a(ihno3_g)

            flux_l(inh3_g,ibin) = kg(inh3_g,ibin)*df_gas(inh3_g,ibin)
            flux_l(ihno3_g,ibin)= kg(ihno3_g,ibin)*df_gas(ihno3_g,ibin)
            END FORTRAN */
    }

    // TODO not sure if to put these unit conversion helpers in the Fluxes struct 
    // or in an entirely separate Impl header file.. placing here in flux struct for now

    KOKKOS_INLINE_FUNCTION static
    void tchem_to_mosaic_gases(const real_type& p, const real_type& t, 
                            const real_type_1d_view_type& state,    // at system i
                            const real_type_1d_view_type& gas_mosaic,
                            const MosaicModelData<DeviceType>& mosaic_model_data) {
        // Fill gas_mosaic with gas values in nmol m^-3
        // Mosaic aerosol species ordering,
        // TChem_Impl_MOSAIC_ModelData.hpp:30-33):
        // const ordinal_type ih2so4_g = 0;  // ioa (inorganic aerosol)
        // const ordinal_type ihno3_g  = 1;  // ioa
        // const ordinal_type ihcl_g   = 2;  // ioa
        // const ordinal_type inh3_g   = 3;  // ioa
        // NOTE: Pretty sure p needs to be in Pa and t in K to be consistent with RUNIV units (J/(mol K)) [maybe make this clear in the argument names?]
        value_type air_num_conc = p / (RUNIV*t); // P / (RT), # mol air m^-3
        value_type ppm_mol_ratio = 1.0e-6; // 1 ppm = 1e-6 mol gas X / 1 mol air
        ordinal_type highest_idx_modeled_gasspec = 3;
        for (int i_spec = 0; i_spec < mosaic_model_data.ngas_volatile; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            ordinal_type i_spec_mosaic = i_spec;
            if (i_spec <= highest_idx_modeled_gasspec) {
                // skip over hcl
                if (i_spec == 2){
                    gas_mosaic(i_spec_mosaic) = 0.0;
                    continue;
                } if (i_spec > 2){
                    i_spec_tchem -= 1; // bring index down by 1 so don't need empty slot for hcl in state
                    // note that i_spec_mosaic doesnt change to ensure proper indexing with mosaic views
                }
                gas_mosaic(i_spec_mosaic) = state(i_spec_tchem)*ppm_mol_ratio*air_num_conc*MOL_TO_NMOL;
            }
            else { // assign unused species to zero
                gas_mosaic(i_spec_mosaic) = 0.0; 
            }
        }
    }

    KOKKOS_INLINE_FUNCTION static
    void tchem_to_mosaic_particles(const ordinal_type& i_part,
                                const real_type_1d_view_type& state,    // at system i
                                const real_type_1d_view_type& num_conc, // at system i
                                const real_type_1d_view_type& aer_liquid,
                                const real_type_1d_view_type& aer_solid,
                                const aerosol_model_data_type& amcd,
                                const MosaicModelData<DeviceType>& mosaic_model_data,
                                const ordinal_type& n_active_gas_species) {
        // convert units TChem -> MOSAIC
        // aerosol: kg/physical particle -> nmol / m^3 (per second?)
        // Mosaic aerosol species ordering,
        // TChem_Impl_MOSAIC_ModelData.hpp:46-64):
        // const ordinal_type iso4_a  = 0;   // <-> ih2so4_g        [Modeled]
        // const ordinal_type ino3_a  = 1;   // <-> ihno3_g         [Modeled]
        // const ordinal_type icl_a   = 2;   // <-> ihcl_g          [NOT Modeled]
        // const ordinal_type inh4_a  = 3;   // <-> inh3_g          [Modeled]
        // const ordinal_type imsa_a  = 4;   // <-> imsa_g          [NOT Modeled]
        // const ordinal_type iaro1_a = 5;   // <-> iaro1_g         [NOT Modeled]
        // const ordinal_type iaro2_a = 6;   // <-> iaro2_g         [NOT Modeled]
        // const ordinal_type ialk1_a = 7;   // <-> ialk1_g         [NOT Modeled]
        // const ordinal_type iole1_a = 8;   // <-> iole1_g         [NOT Modeled]
        // const ordinal_type iapi1_a = 9;   // <-> iapi1_g         [NOT Modeled]
        // const ordinal_type iapi2_a = 10;  // <-> iapi2_g         [NOT Modeled]
        // const ordinal_type ilim1_a = 11;  // <-> ilim1_g         [NOT Modeled]
        // const ordinal_type ilim2_a = 12;  // <-> ilim2_g         [NOT Modeled]
        // const ordinal_type ico3_a  = 13;  // <-> ico2_g          [NOT Modeled]
        // const ordinal_type ina_a   = 14;                         [NOT Modeled]
        // const ordinal_type ica_a   = 15;                         [NOT Modeled]
        // const ordinal_type ioin_a  = 16;                         [NOT Modeled]
        // const ordinal_type ioc_a   = 17;                         [Modeled]
        // const ordinal_type ibc_a   = 18;                         [Modeled]    

        // Ensures the modeled TChem species (sulfate, nitrate, ammonium, OC, BC) 
        // map onto the appropriate MOSAIC species while skipping species that aren't
        // modeled by TChem.

        // ** NOTE: TChem aero species MUST be ordered [SO4, NO3, NH4, OC, BC] in 
        // their YAML for this mapping to work properly **
        
        ordinal_type i_skip = 0;
        for (int i_spec = 0; i_spec < mosaic_model_data.naer; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            ordinal_type i_spec_mosaic = i_spec;

            // skip over species that are not modeled
            if (i_spec == mosaic_model_data.icl_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.imsa_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.iaro1_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.iaro2_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ialk1_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.iole1_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.iapi1_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.iapi2_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ilim1_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ilim2_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ico3_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ina_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ica_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            } if (i_spec == mosaic_model_data.ioin_a) {
                aer_liquid(i_spec_mosaic) = 0.0; 
                aer_solid(i_spec_mosaic) = 0.0; 
                i_skip += 1; 
                continue;
            }
        
            // bring tchem index down by # species skipped
            i_spec_tchem -= i_skip;
    
            value_type MW_ispec_tchem = amcd.molecular_weights(i_spec_tchem);
            ordinal_type part_spec_idx = n_active_gas_species + i_part*amcd.nSpec + i_spec_tchem;
            // assign all aerosol species to liquid 
            // **assumes that particle jaerosolstate==mosaic_model_data.all_liquid always**
            aer_liquid(i_spec_mosaic) = state(part_spec_idx)*num_conc(i_part)*(1/MW_ispec_tchem)*MOL_TO_NMOL;
            aer_solid(i_spec_mosaic) = 0.0;

            // Put OC/BC in liquid or solid?
            
        }
    }

        KOKKOS_INLINE_FUNCTION static
    void mosaic_to_tchem_gases(const real_type& p, const real_type& t, 
                            const real_type_1d_view_type& gas_mosaic,
                            const real_type_1d_view_type& state, 
                            const MosaicModelData<DeviceType>& mosaic_model_data) {
        // Convert gas concentrations from MOSAIC units (nmol/m^3) to TChem (ppm)
        // Mosaic aerosol species ordering,
        // TChem_Impl_MOSAIC_ModelData.hpp:30-33):
        // const ordinal_type ih2so4_g = 0;  // ioa (inorganic aerosol)
        // const ordinal_type ihno3_g  = 1;  // ioa
        // const ordinal_type ihcl_g   = 2;  // ioa
        // const ordinal_type inh3_g   = 3;  // ioa
        // NOTE: Pretty sure p needs to be in Pa and t in K to be consistent with RUNIV units (J/(mol K)) [maybe make this clear in the argument names?]
        value_type air_num_conc = p / (RUNIV*t); // P / (RT), # mol air m^-3
        value_type ppm_mol_ratio = 1.0e-6; // 1 ppm = 1e-6 mol gas X / 1 mol air
        ordinal_type highest_idx_modeled_gasspec = 3;
        for (int i_spec = 0; i_spec < mosaic_model_data.ngas_volatile; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            ordinal_type i_spec_mosaic = i_spec;
            if (i_spec <= highest_idx_modeled_gasspec) {
                // skip over hcl
                if (i_spec == 2){
                    //state(i_spec_tchem) = 0.0;
                    continue;
                } if (i_spec > 2){
                    i_spec_tchem -= 1; // bring index down by 1 so don't need empty slot for hcl in state
                    // note that i_spec_mosaic doesnt change to ensure proper indexing with mosaic views
                }
                state(i_spec_tchem) = gas_mosaic(i_spec_mosaic)*(1/MOL_TO_NMOL)*(1/air_num_conc)*(1/ppm_mol_ratio);
            }
            /*
            else { // assign unused species to zero
                state(i_spec_tchem) = 0.0;
            }
            */
        }
    }

    KOKKOS_INLINE_FUNCTION static
    void mosaic_to_tchem_particles(const ordinal_type& i_part,
                                const real_type_1d_view_type& aer_total,
                                const real_type_1d_view_type& aer_solid,
                                const real_type_1d_view_type& state,
                                const real_type_1d_view_type& num_conc,
                                const aerosol_model_data_type& amcd,
                                const MosaicModelData<DeviceType>& mosaic_model_data,
                                const ordinal_type& n_active_gas_species) {
        // Convert particle i species concentrations from MOSAIC units (nmol/m^3) to 
        // TChem (kg/particle)
        
        // Mosaic aerosol species ordering,
        // TChem_Impl_MOSAIC_ModelData.hpp:46-64):
        // const ordinal_type iso4_a  = 0;   // <-> ih2so4_g        [Modeled]
        // const ordinal_type ino3_a  = 1;   // <-> ihno3_g         [Modeled]
        // const ordinal_type icl_a   = 2;   // <-> ihcl_g          [NOT Modeled]
        // const ordinal_type inh4_a  = 3;   // <-> inh3_g          [Modeled]
        // const ordinal_type imsa_a  = 4;   // <-> imsa_g          [NOT Modeled]
        // const ordinal_type iaro1_a = 5;   // <-> iaro1_g         [NOT Modeled]
        // const ordinal_type iaro2_a = 6;   // <-> iaro2_g         [NOT Modeled]
        // const ordinal_type ialk1_a = 7;   // <-> ialk1_g         [NOT Modeled]
        // const ordinal_type iole1_a = 8;   // <-> iole1_g         [NOT Modeled]
        // const ordinal_type iapi1_a = 9;   // <-> iapi1_g         [NOT Modeled]
        // const ordinal_type iapi2_a = 10;  // <-> iapi2_g         [NOT Modeled]
        // const ordinal_type ilim1_a = 11;  // <-> ilim1_g         [NOT Modeled]
        // const ordinal_type ilim2_a = 12;  // <-> ilim2_g         [NOT Modeled]
        // const ordinal_type ico3_a  = 13;  // <-> ico2_g          [NOT Modeled]
        // const ordinal_type ina_a   = 14;                         [NOT Modeled]
        // const ordinal_type ica_a   = 15;                         [NOT Modeled]
        // const ordinal_type ioin_a  = 16;                         [NOT Modeled]
        // const ordinal_type ioc_a   = 17;                         [Modeled]
        // const ordinal_type ibc_a   = 18;                         [Modeled]                

        // Ensures the modeled MOSAIC species (sulfate, nitrate, ammonium, OC, BC) 
        // map back onto the appropriate TChem species while skipping species that aren't
        // modeled by TChem.

        // ** NOTE: TChem aero species MUST be ordered [SO4, NO3, NH4, OC, BC] in 
        // their YAML for this mapping to work properly **

        ordinal_type i_skip = 0;
        for (int i_spec = 0; i_spec < mosaic_model_data.naer; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            ordinal_type i_spec_mosaic = i_spec;

            // skip over species that are not modeled
            if (i_spec == mosaic_model_data.icl_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.imsa_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.iaro1_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.iaro2_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.ialk1_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.iole1_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.iapi1_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.iapi2_a) {i_skip += 1; continue;}
            if (i_spec == mosaic_model_data.ilim1_a) {i_skip += 1; continue;}
            if (i_spec == mosaic_model_data.ilim2_a) {i_skip += 1; continue;}
            if (i_spec == mosaic_model_data.ico3_a) {i_skip += 1; continue;}
            if (i_spec == mosaic_model_data.ina_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.ica_a) {i_skip += 1; continue;} 
            if (i_spec == mosaic_model_data.ioin_a) {i_skip += 1; continue;} 
            
            i_spec_tchem -= i_skip; // bring index down by # of species skipped 
            // note that i_spec_mosaic doesnt change to ensure proper indexing with mosaic views

            value_type MW_ispec_tchem = amcd.molecular_weights(i_spec_tchem);
            ordinal_type part_spec_idx = n_active_gas_species + i_part*amcd.nSpec + i_spec_tchem;
            //state(part_spec_idx) = state(part_spec_idx)*num_conc(i_part)*(1/MW_ispec_tchem)*MOL_TO_NMOL;
            // NOTE: assume the num_conc fills to some non-negative val so this cant eval to 1/0?
            // NOTE: also assuming all mass is in the liquid phase, add solids?
            state(part_spec_idx) = aer_total(i_spec_mosaic)*(1/MOL_TO_NMOL)*(MW_ispec_tchem)*(1/num_conc(i_part)); 
            //num_conc(i_part) = 0.0;

        }
    }

    KOKKOS_INLINE_FUNCTION static
    void mosaic_to_tchem_gas_fluxes(const real_type&p, 
                                    const real_type&t, 
                                    const real_type_1d_view_type& gas_flux,
                                    const MosaicModelData<DeviceType>& mosaic_model_data) {

        value_type air_num_conc = p / (RUNIV*t); // P / (RT), # mol air m^-3
        value_type ppm_mol_ratio = 1.0e-6; // 1 ppm = 1e-6 mol gas X / 1 mol air
                                
        for (int i_spec = 0; i_spec < mosaic_model_data.ngas_volatile; i_spec++){
            // write in place to avoid additional scratch view for output
            gas_flux(i_spec) = gas_flux(i_spec)*(1/MOL_TO_NMOL)*(1/air_num_conc)*(1/ppm_mol_ratio);
        }

    } 

    KOKKOS_INLINE_FUNCTION static
    void mosaic_to_tchem_particle_fluxes(const ordinal_type& i_part, 
                                        const real_type_1d_view_type& particle_flux, 
                                        const real_type_1d_view_type&num_conc, 
                                        const aerosol_model_data_type& amcd,
                                        const MosaicModelData<DeviceType>& mosaic_model_data) {
        
        ordinal_type highest_idx_modeled_semivol = 3;                                    
        for (int i_spec = 0; i_spec < mosaic_model_data.naer; i_spec++){
            ordinal_type i_spec_tchem = i_spec;
            if (i_spec <= highest_idx_modeled_semivol) {
                // skip over Cl
                if (i_spec == 2){
                    particle_flux(i_spec) = 0.0;
                    continue;
                } if (i_spec > 2){
                    i_spec_tchem -= 1; // bring index down by 1 so don't need empty slot for Cl in state
                    // note that i_spec_mosaic doesnt change to ensure proper indexing with mosaic views
                }
                // write in place to avoid additional scratch view for output
                value_type MW_ispec_tchem = amcd.molecular_weights(i_spec_tchem);
                particle_flux(i_spec) = particle_flux(i_spec)*(1/MOL_TO_NMOL)*(MW_ispec_tchem)*(1/num_conc(i_part)); 
            }
            else { // assign unused species flux to zero
                particle_flux(i_spec) = 0.0;
            }
        }

    }

};



} // namespace Impl
} // namespace TChem

#endif