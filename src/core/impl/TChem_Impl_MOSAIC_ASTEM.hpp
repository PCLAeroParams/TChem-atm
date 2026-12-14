#ifndef __TCHEM_IMPL_MOSAIC_ASTEM_HPP__
#define __TCHEM_IMPL_MOSAIC_ASTEM_HPP__

  KOKKOS_INLINE_FUNCTION static
  void aerosol_water_up(const MosaicModelData<DeviceType>& mosaic,
                        const real_type_1d_view_type& electrolyte_total,
                        real_type& aerosol_water) {

    real_type dum = 0.0;

    // TODO: change this for loop to a parallel_reduce
    for (ordinal_type je = 0; je < mosaic.nsalt + 4; je++) {
      real_type molality = 0.0;
      bin_molality_60(mosaic, je, molality);
      dum += 1.e-9*electrolyte_total(je)/molality;
    }

    aerosol_water = dum;
  } // aerosol_water_up

  KOKKOS_INLINE_FUNCTION static
  void degas_nh3(const MosaicModelData<DeviceType>& mosaic,
                 const real_type& jp,
                 const real_type_1d_view_type& electrolyte,
                 const real_type_1d_view_type& store,
                 const real_type_1d_view_type& aer_curr,
                 const real_type_1d_view_type& aer_solid,
                 const real_type_1d_view_type& aer_liquid,
                 const real_type_1d_view_type& aer_total,
                 const real_type_1d_view_type& gas) {

    store(mosaic.inh4_a) = max(0.0, store(mosaic.inh4_a));

    gas(mosaic.inh3_g) = gas(mosaic.inh3_g) + store(mosaic.inh4_a);
  
    aer_curr(mosaic.inh4_a) = (aer_curr(mosaic.inh4_a)) - (store(mosaic.inh4_a));
    aer_curr(mosaic.inh4_a) = max(0.0, aer_curr(mosaic.inh4_a));

  // also do it for jtotal
    if(jp != mosaic.jtotal) {
      aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    }

    store(mosaic.inh4_a) = 0.0;
  } // degas_nh3

  KOKKOS_INLINE_FUNCTION static
  void degas_hcl(const MosaicModelData<DeviceType>& mosaic,
                 const real_type& jp,
                 const real_type_1d_view_type& electrolyte,
                 const real_type_1d_view_type& store,
                 const real_type_1d_view_type& aer_curr,
                 const real_type_1d_view_type& aer_solid,
                 const real_type_1d_view_type& aer_liquid,
                 const real_type_1d_view_type& aer_total,
                 const real_type_1d_view_type& gas) {

    store(mosaic.icl_a) = max(0.0, store(mosaic.icl_a));

    gas(mosaic.ihcl_g) = gas(mosaic.ihcl_g) + store(mosaic.icl_a);

    aer_curr(mosaic.icl_a) = (aer_curr(mosaic.icl_a)) - (store(mosaic.icl_a));
    aer_curr(mosaic.icl_a) = max(0.0, aer_curr(mosaic.icl_a));

    // also do it for jtotal
    if(jp != mosaic.jtotal) {
      aer_total(mosaic.icl_a) = aer_solid(mosaic.icl_a) + aer_liquid(mosaic.icl_a);
    }

    electrolyte(mosaic.jhcl) = 0.0;
    store(mosaic.icl_a) = 0.0;
  } // degas_hcl

  KOKKOS_INLINE_FUNCTION static
  void degas_hno3(const MosaicModelData<DeviceType>& mosaic,
                  const real_type& jp,
                  const real_type_1d_view_type& electrolyte,
                  const real_type_1d_view_type& store,
                  const real_type_1d_view_type& aer_curr,
                  const real_type_1d_view_type& aer_solid,
                  const real_type_1d_view_type& aer_liquid,
                  const real_type_1d_view_type& aer_total,
                  const real_type_1d_view_type& gas) {
    
    store(mosaic.ino3_a) = max(0.0, store(mosaic.ino3_a));
    
    gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) + store(mosaic.ino3_a);

    aer_curr(mosaic.ino3_a) = (aer_curr(mosaic.ino3_a)) - (store(mosaic.ino3_a));
    aer_curr(mosaic.ino3_a) = max(0.0, aer_curr(mosaic.ino3_a));

    // also do it for jtotal
    if(jp != mosaic.jtotal) {
      aer_total(mosaic.ino3_a) = aer_solid(mosaic.ino3_a) + aer_liquid(mosaic.ino3_a);
    }

    electrolyte(mosaic.jhno3) = 0.0;
    store(mosaic.ino3_a) = 0.0;
  } // degas_hno3

  KOKKOS_INLINE_FUNCTION static
  void conform_electrolytes(const MosaicModelData<DeviceType>& mosaic,
                            const real_type& jp,
                            const real_type_1d_view_type& aer_curr,
                            const real_type_1d_view_type& aer_solid,
                            const real_type_1d_view_type& aer_liquid,
                            const real_type_1d_view_type& aer_total,
                            const real_type_1d_view_type& gas,
                            const real_type_1d_view_type& store,
                            const real_type_1d_view_type& electrolyte,
                            const real_type_1d_view_type& total_species,
                            real_type& tot_cl_in,
                            real_type& electrolyte_sum,
                            const real_type_1d_view_type& epercent,
                            real_type& aer_sum,
                            const real_type_1d_view_type& aer_percent) {

    // remove negative concentrations if any 
    for (int i = 0; i < mosaic.naer; i++) {
      aer_curr(i) = max(0.0, aer_curr(i));
    }

    real_type XT = 0.0;
    calculate_XT(mosaic, aer_curr, XT);

    ordinal_type iXT_case = 0;
    if (XT >= 1.9999 || XT < 0.0) {
      iXT_case = 1; // near neutral (acidity is caused by HCl and/or HNO3)
    } else {
      iXT_case = 2; // acidic (acidity is caused by excess H2SO4)
    }

    // initialize 
    // put aer(*) into store(*)
    store(mosaic.iso4_a) = aer_curr(mosaic.iso4_a);
    store(mosaic.ino3_a) = aer_curr(mosaic.ino3_a);
    store(mosaic.icl_a)  = aer_curr(mosaic.icl_a);
    store(mosaic.imsa_a) = aer_curr(mosaic.imsa_a);
    store(mosaic.ico3_a) = aer_curr(mosaic.ico3_a);
    store(mosaic.inh4_a) = aer_curr(mosaic.inh4_a);
    store(mosaic.ina_a)  = aer_curr(mosaic.ina_a);
    store(mosaic.ica_a)  = aer_curr(mosaic.ica_a);

    for (int j = 0; j < mosaic.nelectrolyte; j++) {
      electrolyte(j) = 0.0;
    }

    if (iXT_case == 1) {
      form_caso4(mosaic, electrolyte, store);
      form_camsa2(mosaic, electrolyte, store);
      form_na2so4(mosaic, electrolyte, store);
      form_namsa(mosaic, electrolyte, store);
      form_cano3(mosaic, electrolyte, store);
      form_nano3(mosaic, electrolyte, store);
      form_nacl(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas, total_species, tot_cl_in);
      form_cacl2(mosaic, electrolyte, store);
      form_caco3(mosaic, jp, electrolyte, aer_curr, store);
      form_nh4so4(mosaic, electrolyte, store);
      form_nh4msa(mosaic, electrolyte, store);
      form_nh4no3(mosaic, electrolyte, store);
      form_nh4cl(mosaic, electrolyte, store);
      form_msa(mosaic, electrolyte, store);
      degas_hno3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      degas_hcl(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      degas_nh3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
    } else if (iXT_case == 2) {
      form_caso4(mosaic, electrolyte, store);
      form_camsa2(mosaic, electrolyte, store);
      form_namsa(mosaic, electrolyte, store);
      form_nh4msa(mosaic, electrolyte, store);
      form_msa(mosaic, electrolyte, store);

      if (store(mosaic.iso4_a) != 0.0) { // goto 10 otherwise
        real_type XT_prime = (store(mosaic.ina_a) + store(mosaic.inh4_a)) / store(mosaic.iso4_a);
        real_type XNa_prime = 0.5*store(mosaic.ina_a) / store(mosaic.iso4_a) + 1.0;
        if (XT_prime >= XNa_prime) {
          form_na2so4(mosaic, electrolyte, store);
          real_type XNH4_prime = 0.0;
          if (store(mosaic.iso4_a) > 1e-15) {
            XNH4_prime = store(mosaic.inh4_a) / store(mosaic.iso4_a);
          }

          if (XNH4_prime >= 1.5) {
            form_nh4so4_lvcite(mosaic, electrolyte, store);
          } else {
            form_lvcite_nh4hso4(mosaic, electrolyte, store);
          }

        } else if (XT_prime >= 1.0) {
          form_nh4hso4(mosaic, electrolyte, store);
          form_na2so4_nahso4(mosaic, electrolyte, store);
        } else if (XT_prime < 1.0) {
          form_nahso4(mosaic, electrolyte, store);
          form_nh4hso4(mosaic, electrolyte, store);
          form_h2so4(mosaic, electrolyte, store);
        }
      }

      degas_hno3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      degas_hcl(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      degas_nh3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
    }

    electrolytes_to_ions(mosaic, aer_curr, electrolyte, aer_sum, aer_percent);

    real_type sum_dum = 0.0;
    for (int je = 0; je < mosaic.nelectrolyte; je++) {
      electrolyte(je) = max(0.0, electrolyte(je));
      sum_dum += electrolyte(je);
    }

    if (sum_dum == 0.0) {
      sum_dum = 1.0;
    }
    electrolyte_sum = sum_dum;

    for (int je = 0; je < mosaic.nelectrolyte; je++) {
      epercent(je) = 100.0*electrolyte(je)/sum_dum;
    }

    sum_dum = aer_curr(mosaic.ica_a)  +
              aer_curr(mosaic.ina_a)  +
              aer_curr(mosaic.inh4_a) +
              aer_curr(mosaic.iso4_a) +
              aer_curr(mosaic.ino3_a) +
              aer_curr(mosaic.icl_a)  +
              aer_curr(mosaic.imsa_a) +
              aer_curr(mosaic.ico3_a);
    
    if (sum_dum == 0.0) {
      sum_dum = 1.0;
    }
    aer_sum = sum_dum;

    aer_percent(mosaic.ica_a) = 100.0*aer_curr(mosaic.ica_a)/sum_dum;
    aer_percent(mosaic.ina_a) = 100.0*aer_curr(mosaic.ina_a)/sum_dum;
    aer_percent(mosaic.inh4_a)= 100.0*aer_curr(mosaic.inh4_a)/sum_dum;
    aer_percent(mosaic.iso4_a)= 100.0*aer_curr(mosaic.iso4_a)/sum_dum;
    aer_percent(mosaic.ino3_a)= 100.0*aer_curr(mosaic.ino3_a)/sum_dum;
    aer_percent(mosaic.icl_a) = 100.0*aer_curr(mosaic.icl_a)/sum_dum;
    aer_percent(mosaic.imsa_a)= 100.0*aer_curr(mosaic.imsa_a)/sum_dum;
    aer_percent(mosaic.ico3_a)= 100.0*aer_curr(mosaic.ico3_a)/sum_dum;

    // Final consistency enforcement
    if (jp == mosaic.jtotal) {
      for (ordinal_type i = 0; i < mosaic.naer; ++i) {
        aer_total(i) = aer_curr(i);
      }
    }
  } // conform_electrolytes

  KOKKOS_INLINE_FUNCTION static
  void form_electrolytes(const MosaicModelData<DeviceType>& mosaic,
                         const real_type& jp,
                         const real_type_1d_view_type& aer_curr,
                         const real_type_1d_view_type& aer_solid,
                         const real_type_1d_view_type& aer_liquid,
                         const real_type_1d_view_type& aer_total,
                         const real_type_1d_view_type& gas,
                         const real_type_1d_view_type& store,
                         const real_type_1d_view_type& electrolyte,
                         const real_type_1d_view_type& total_species,
                         real_type& tot_cl_in,
                         real_type& electrolyte_sum,
                         const real_type_1d_view_type& epercent,
                         real_type& aer_sum,
                         const real_type_1d_view_type& aer_percent) {
             
    // remove negative concentrations if any 
    for (int i = 0; i < mosaic.naer; i++) {
      aer_curr(i) = max(0.0, aer_curr(i));
    }

    real_type XT = 0.0;
    calculate_XT(mosaic, aer_curr, XT);

    ordinal_type iXT_case = 0;
    if (XT >= 1.9999 || XT < 0.0) {
      iXT_case = 1; // near neutral (acidity is caused by HCl and/or HNO3)
    } else {
      iXT_case = 2; // acidic (acidity is caused by excess H2SO4)
    }

    // initialize 
    // put aer(*) into store(*)
    store(mosaic.iso4_a) = aer_curr(mosaic.iso4_a);
    store(mosaic.ino3_a) = aer_curr(mosaic.ino3_a);
    store(mosaic.icl_a)  = aer_curr(mosaic.icl_a);
    store(mosaic.imsa_a) = aer_curr(mosaic.imsa_a);
    store(mosaic.ico3_a) = aer_curr(mosaic.ico3_a);
    store(mosaic.inh4_a) = aer_curr(mosaic.inh4_a);
    store(mosaic.ina_a)  = aer_curr(mosaic.ina_a);
    store(mosaic.ica_a)  = aer_curr(mosaic.ica_a);

    for (int j = 0; j < mosaic.nelectrolyte; j++) {
      electrolyte(j) = 0.0;
    }

    // XT >= 2: sulfate deficient
    if (iXT_case == 1) {
      form_caso4(mosaic, electrolyte, store);
      form_camsa2(mosaic, electrolyte, store);
      form_na2so4(mosaic, electrolyte, store);
      form_namsa(mosaic, electrolyte, store);
      form_cano3(mosaic, electrolyte, store);
      form_nano3(mosaic, electrolyte, store);
      form_nacl(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas, total_species, tot_cl_in);
      form_cacl2(mosaic, electrolyte, store);
      form_caco3(mosaic, jp, electrolyte, aer_curr, store);
      form_nh4so4(mosaic, electrolyte, store);
      form_nh4msa(mosaic, electrolyte, store);
      form_nh4no3(mosaic, electrolyte, store);
      form_nh4cl(mosaic, electrolyte, store);
      form_msa(mosaic, electrolyte, store);

      if (jp == mosaic.jsolid) {
        degas_hno3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
        degas_hcl(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
        degas_nh3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      } else {
        form_hno3(mosaic, electrolyte, store);
        form_hcl(mosaic, electrolyte, store);
        degas_nh3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      }

    } else if (iXT_case == 2) {
      // XT < 2: sulfate enough or sulfate excess
      form_caso4(mosaic, electrolyte, store);
      form_camsa2(mosaic, electrolyte, store);
      form_namsa(mosaic, electrolyte, store);
      form_nh4msa(mosaic, electrolyte, store);
      form_msa(mosaic, electrolyte, store);

      if (store(mosaic.iso4_a) != 0.0) { // goto 10 otherwise
        real_type XT_prime = (store(mosaic.ina_a) + store(mosaic.inh4_a)) / store(mosaic.iso4_a);
        real_type XNa_prime = 0.5*store(mosaic.ina_a) / store(mosaic.iso4_a) + 1.0;
        if (XT_prime >= XNa_prime) {
          form_na2so4(mosaic, electrolyte, store);
          real_type XNH4_prime = 0.0;
          if (store(mosaic.iso4_a) > 1e-15) {
            XNH4_prime = store(mosaic.inh4_a) / store(mosaic.iso4_a);
          }

          if (XNH4_prime >= 1.5) {
            form_nh4so4_lvcite(mosaic, electrolyte, store);
          } else {
            form_lvcite_nh4hso4(mosaic, electrolyte, store);
          }

        } else if (XT_prime >= 1.0) {
          form_nh4hso4(mosaic, electrolyte, store);
          form_na2so4_nahso4(mosaic, electrolyte, store);
        } else if (XT_prime < 1.0) {
          form_nahso4(mosaic, electrolyte, store);
          form_nh4hso4(mosaic, electrolyte, store);
          form_h2so4(mosaic, electrolyte, store);
        }
      }

      if (jp == mosaic.jsolid) {
        degas_hno3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
        degas_hcl(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
        degas_nh3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      } else {
        form_hno3(mosaic, electrolyte, store);
        form_hcl(mosaic, electrolyte, store);
        degas_nh3(mosaic, jp, electrolyte, store, aer_curr, aer_solid, aer_liquid, aer_total, gas);
      }
    }

    electrolytes_to_ions(mosaic, aer_curr, electrolyte, aer_sum, aer_percent);

    real_type sum_dum = 0.0;
    for (int je = 0; je < mosaic.nelectrolyte; je++) {
      electrolyte(je) = max(0.0, electrolyte(je));
      sum_dum += electrolyte(je);
    }

    if (sum_dum == 0.0) {
      sum_dum = 1.0;
    }
    electrolyte_sum = sum_dum;

    for (int je = 0; je < mosaic.nelectrolyte; je++) {
      epercent(je) = 100.0*electrolyte(je)/sum_dum;
    }

    sum_dum = aer_curr(mosaic.ica_a)  +
              aer_curr(mosaic.ina_a)  +
              aer_curr(mosaic.inh4_a) +
              aer_curr(mosaic.iso4_a) +
              aer_curr(mosaic.ino3_a) +
              aer_curr(mosaic.icl_a)  +
              aer_curr(mosaic.imsa_a) +
              aer_curr(mosaic.ico3_a);
    
    if (sum_dum == 0.0) {
      sum_dum = 1.0;
    }
    aer_sum = sum_dum;

    aer_percent(mosaic.ica_a) = 100.0*aer_curr(mosaic.ica_a)/sum_dum;
    aer_percent(mosaic.ina_a) = 100.0*aer_curr(mosaic.ina_a)/sum_dum;
    aer_percent(mosaic.inh4_a)= 100.0*aer_curr(mosaic.inh4_a)/sum_dum;
    aer_percent(mosaic.iso4_a)= 100.0*aer_curr(mosaic.iso4_a)/sum_dum;
    aer_percent(mosaic.ino3_a)= 100.0*aer_curr(mosaic.ino3_a)/sum_dum;
    aer_percent(mosaic.icl_a) = 100.0*aer_curr(mosaic.icl_a)/sum_dum;
    aer_percent(mosaic.imsa_a)= 100.0*aer_curr(mosaic.imsa_a)/sum_dum;
    aer_percent(mosaic.ico3_a)= 100.0*aer_curr(mosaic.ico3_a)/sum_dum;

    // Final consistency enforcement
    if (jp == mosaic.jtotal) {
      for (ordinal_type i = 0; i < mosaic.naer; ++i) {
        aer_total(i) = aer_curr(i);
      }
    }
  } // form_electrolytes

  KOKKOS_INLINE_FUNCTION static
  void absorb_tiny_nh4cl(const MosaicModelData<DeviceType>& mosaic,
                         const real_type_1d_view_type& aer_solid,
                         const real_type_1d_view_type& aer_liquid,
                         const real_type_1d_view_type& aer_total,
                         const real_type_1d_view_type& gas,
                         const real_type& delta_nh3_max,
                         const real_type& delta_hcl_max,
                         const real_type& electrolyte_sum) {

    real_type small_gas = 0.01 * min(delta_nh3_max, delta_hcl_max);
    real_type small_aer = 0.01 * electrolyte_sum;
    if (small_aer == 0.0) {
      small_aer = small_gas;
    }

    real_type small_amt = min(small_gas, small_aer);

    aer_liquid(mosaic.inh4_a) = aer_liquid(mosaic.inh4_a) + small_amt;
    aer_liquid(mosaic.icl_a)  = aer_liquid(mosaic.icl_a)  + small_amt;

    aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    aer_total(mosaic.icl_a)  = aer_solid(mosaic.icl_a)  + aer_liquid(mosaic.icl_a);

    gas(mosaic.inh3_g) = gas(mosaic.inh3_g) - small_amt;
    gas(mosaic.ihcl_g) = gas(mosaic.ihcl_g) - small_amt;
  } // absorb_tiny_nh4cl
  
  KOKKOS_INLINE_FUNCTION static
  void absorb_tiny_nh4no3(const MosaicModelData<DeviceType>& mosaic,
                          const real_type_1d_view_type& aer_solid,
                          const real_type_1d_view_type& aer_liquid,
                          const real_type_1d_view_type& aer_total,
                          const real_type_1d_view_type& gas,
                          const real_type& delta_nh3_max,
                          const real_type& delta_hno3_max,
                          const real_type& electrolyte_sum_total) {

    real_type small_gas = 0.01 * min(delta_nh3_max, delta_hno3_max);
    real_type small_aer = 0.01 * electrolyte_sum_total;
    if (small_aer == 0.0) {
      small_aer = small_gas;
    }

    real_type small_amt = min(small_gas, small_aer);

    aer_liquid(mosaic.inh4_a) = aer_liquid(mosaic.inh4_a) + small_amt;
    aer_liquid(mosaic.ino3_a) = aer_liquid(mosaic.ino3_a) + small_amt;

    aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    aer_total(mosaic.ino3_a) = aer_solid(mosaic.ino3_a) + aer_liquid(mosaic.ino3_a);

    gas(mosaic.inh3_g)  = gas(mosaic.inh3_g)  - small_amt;
    gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) - small_amt;
  } // absorb_tiny_nh4no3

  KOKKOS_INLINE_FUNCTION static
  void degas_tiny_nh4no3(const MosaicModelData<DeviceType>& mosaic,
                         const real_type_1d_view_type& aer_solid,
                         const real_type_1d_view_type& aer_liquid,
                         const real_type_1d_view_type& aer_total,
                         const real_type_1d_view_type& gas,
                         const real_type_1d_view_type& electrolyte_liquid) {

    real_type small_amt = 0.01 * electrolyte_liquid(mosaic.jnh4no3);

    aer_liquid(mosaic.inh4_a) = aer_liquid(mosaic.inh4_a) - small_amt;
    aer_liquid(mosaic.ino3_a) = aer_liquid(mosaic.ino3_a) - small_amt;

    // update jtotal
    aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    aer_total(mosaic.ino3_a) = aer_solid(mosaic.ino3_a) + aer_liquid(mosaic.ino3_a);

    // update gas
    gas(mosaic.inh3_g)  = gas(mosaic.inh3_g)  + small_amt;
    gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) + small_amt;

    return;
  } // degas_tiny_nh4no3

  KOKKOS_INLINE_FUNCTION static
  void degas_tiny_nh4cl(const MosaicModelData<DeviceType>& mosaic,
                        const real_type_1d_view_type& aer_solid,
                        const real_type_1d_view_type& aer_liquid,
                        const real_type_1d_view_type& aer_total,
                        const real_type_1d_view_type& gas,
                        const real_type_1d_view_type& electrolyte_liquid) {

    real_type small_amt = 0.01 * electrolyte_liquid(mosaic.jnh4cl);

    aer_liquid(mosaic.inh4_a) = aer_liquid(mosaic.inh4_a) - small_amt;
    aer_liquid(mosaic.icl_a)  = aer_liquid(mosaic.icl_a)  - small_amt;

    // update jtotal
    aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    aer_total(mosaic.icl_a)  = aer_solid(mosaic.icl_a)  + aer_liquid(mosaic.icl_a);

    // update gas
    gas(mosaic.inh3_g) = gas(mosaic.inh3_g) + small_amt;
    gas(mosaic.ihcl_g) = gas(mosaic.ihcl_g) + small_amt;

    return;
  } // degas_tiny_nh4cl

  KOKKOS_INLINE_FUNCTION static
  void absorb_tiny_hno3(const MosaicModelData<DeviceType>& mosaic,
                        const real_type_1d_view_type& aer_solid,
                        const real_type_1d_view_type& aer_liquid,
                        const real_type_1d_view_type& aer_total,
                        const real_type_1d_view_type& gas,
                        const real_type& delta_hno3_max) {

    real_type small_aer, small_amt, small_gas;

    small_gas = 0.01 * delta_hno3_max;
    small_aer = 0.01 * aer_liquid(mosaic.icl_a);

    small_amt = min(small_gas, small_aer);

    // absorb tiny hno3
    aer_liquid(mosaic.ino3_a) = aer_liquid(mosaic.ino3_a) + small_amt;
    aer_total(mosaic.ino3_a)  = aer_solid(mosaic.ino3_a) + aer_liquid(mosaic.ino3_a);
    gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) - small_amt;

    // degas tiny hcl
    aer_liquid(mosaic.icl_a) = aer_liquid(mosaic.icl_a) - small_amt;
    aer_total(mosaic.icl_a)  = aer_solid(mosaic.icl_a) + aer_liquid(mosaic.icl_a);

    // update gas
    gas(mosaic.ihcl_g) = gas(mosaic.ihcl_g) + small_amt;

    return;
  } // absorb_tiny_hno3

  KOKKOS_INLINE_FUNCTION static
  void absorb_tiny_hcl(const MosaicModelData<DeviceType>& mosaic,
                       const real_type_1d_view_type& aer_solid,
                       const real_type_1d_view_type& aer_liquid,
                       const real_type_1d_view_type& aer_total,
                       const real_type_1d_view_type& gas,
                       const real_type& delta_hcl_max) {

    real_type small_aer, small_amt, small_gas;

    small_gas = 0.01 * delta_hcl_max;
    small_aer = 0.01 * aer_liquid(mosaic.ino3_a);

    small_amt = min(small_gas, small_aer);

    // absorb tiny hcl
    aer_liquid(mosaic.icl_a) = aer_liquid(mosaic.icl_a) + small_amt;
    aer_total(mosaic.icl_a)  = aer_solid(mosaic.icl_a) + aer_liquid(mosaic.icl_a);
    gas(mosaic.ihcl_g) = gas(mosaic.ihcl_g) - small_amt;

    // degas tiny hno3
    aer_liquid(mosaic.ino3_a) = aer_liquid(mosaic.ino3_a) - small_amt;
    aer_total(mosaic.ino3_a)  = aer_solid(mosaic.ino3_a) + aer_liquid(mosaic.ino3_a);

    // update gas
    gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) + small_amt;

    return;
  } // absorb_tiny_hcl

  KOKKOS_INLINE_FUNCTION static
  void equilibrate_acids(const MosaicModelData<DeviceType>& mosaic,
                         const real_type_1d_view_type& Keq_ll,
                         const real_type_1d_view_type& Keq_gl,
                         const real_type& water_a,
                         const real_type_1d_view_type& gam,
                         const real_type_1d_view_type& aer_solid,
                         const real_type_1d_view_type& aer_liquid,
                         const real_type_1d_view_type& aer_total,
                         const real_type_1d_view_type& gas,
                         const real_type_1d_view_type& total_species,
                         real_type& tot_cl_in,
                         const real_type_1d_view_type& electrolyte_liquid,
                         const real_type_1d_view_type& electrolyte_total,
                         real_type& electrolyte_sum_liquid,
                         const real_type_1d_view_type& epercent_liquid,
                         real_type& aer_sum_liquid,
                         const real_type_1d_view_type& aer_percent_liquid,
                         const real_type_1d_view_type& ma,
                         const real_type_1d_view_type& mc,
                         const real_type_1d_view_type& activity,
                         const real_type_1d_view_type& store) {

    if (gas(mosaic.ihcl_g)*gas(mosaic.ihno3_g) > 0.0) {
      equilibrate_hcl_and_hno3(mosaic, Keq_ll, Keq_gl, water_a, gam,
                               aer_solid, aer_liquid, aer_total, gas, total_species, tot_cl_in,
                               electrolyte_liquid, electrolyte_total, electrolyte_sum_liquid,
                               epercent_liquid, aer_sum_liquid, aer_percent_liquid,
                               ma, mc, activity, store);
    } else if (gas(mosaic.ihcl_g) > 0.0) {
      equilibrate_hcl(mosaic, Keq_ll, Keq_gl, water_a, gam,
                      aer_solid, aer_liquid, aer_total, gas, total_species, tot_cl_in,
                      electrolyte_liquid, electrolyte_total, electrolyte_sum_liquid,
                      epercent_liquid, aer_sum_liquid, aer_percent_liquid,
                      ma, mc, activity, store);
    } else if (gas(mosaic.ihno3_g) > 0.0) {
      equilibrate_hno3(mosaic, Keq_ll, Keq_gl, water_a, gam,
                       aer_solid, aer_liquid, aer_total, gas, total_species, tot_cl_in,
                       electrolyte_liquid, electrolyte_total, electrolyte_sum_liquid,
                       epercent_liquid, aer_sum_liquid, aer_percent_liquid,
                       ma, mc, activity, store);
    }

    return;
  } // equilibrate_acids

  KOKKOS_INLINE_FUNCTION static
  void equilibrate_hcl(const MosaicModelData<DeviceType>& mosaic,
                       const real_type_1d_view_type& Keq_ll,
                       const real_type_1d_view_type& Keq_gl,
                       const real_type& water_a,
                       const real_type_1d_view_type& gam,
                       const real_type_1d_view_type& aer_solid,
                       const real_type_1d_view_type& aer_liquid,
                       const real_type_1d_view_type& aer_total,
                       const real_type_1d_view_type& gas,
                       const real_type_1d_view_type& total_species,
                       real_type& tot_cl_in,
                       const real_type_1d_view_type& electrolyte_liquid,
                       const real_type_1d_view_type& electrolyte_total,
                       real_type& electrolyte_sum_liquid,
                       const real_type_1d_view_type& epercent_liquid,
                       real_type& aer_sum_liquid,
                       const real_type_1d_view_type& aer_percent_liquid,
                       const real_type_1d_view_type& ma,
                       const real_type_1d_view_type& mc,
                       const real_type_1d_view_type& activity,
                       const real_type_1d_view_type& store) {

    real_type a, aerH, aerHSO4, aerSO4, b, c, dum, Kdash_hcl, mH, Tcl, W, Z;

    aerSO4  = ma(mosaic.ja_so4) *water_a*1.e+9;
    aerHSO4 = ma(mosaic.ja_hso4)*water_a*1.e+9;

    Tcl = aer_liquid(mosaic.icl_a) + gas(mosaic.ihcl_g); // nmol/m^3(air)
    Kdash_hcl = Keq_gl(3)*1.e+18/ats<real_type>::pow(gam(mosaic.jhcl), 2.); // (nmol^2/kg^2)/(nmol/m^3(air))
    Z = (    aer_liquid(mosaic.ina_a)  +   // nmol/m^3(air)
             aer_liquid(mosaic.inh4_a) +
         2.0*aer_liquid(mosaic.ica_a) ) -
        (2.0*aerSO4  +
             aerHSO4 +
             aer_liquid(mosaic.ino3_a) );

    W = water_a; // kg/m^3(air)

    Kdash_hcl = Keq_gl(3)*1.e+18/ats<real_type>::pow(gam(mosaic.jhcl), 2.); // (nmol^2/kg^2)/(nmol/m^3(air))
    a = 1.0;
    b = ((Kdash_hcl*W) + (Z/W))*1.e-9;
    c = Kdash_hcl*(Z - Tcl)*1.e-18;

    dum = ((b*b) - (4.0*a*c));
    if (dum < 0.0) return; // no real root

    if (c < 0.0) {
      quadratic(a, b, c, mH); // mol/kg(water)
      aerH = mH*W*1.e+9;
      aer_liquid(mosaic.icl_a) = ((aerH) + (Z));
    } else {
      mH = ats<real_type>::sqrt(Keq_ll(2));
    }

    form_electrolytes(mosaic, mosaic.jliquid,
                      aer_liquid, aer_solid, aer_liquid, aer_total, gas, store,
                      electrolyte_liquid, total_species, tot_cl_in,
                      electrolyte_sum_liquid, epercent_liquid, aer_sum_liquid, aer_percent_liquid);

    // update gas phase concentration
    gas(mosaic.ihcl_g) = ((Tcl) - (aer_liquid(mosaic.icl_a)));

    // update the following molalities
    ma(mosaic.ja_so4)  = 1.e-9*aerSO4/water_a;
    ma(mosaic.ja_hso4) = 1.e-9*aerHSO4/water_a;
    ma(mosaic.ja_no3)  = 1.e-9*aer_liquid(mosaic.ino3_a)/water_a;
    ma(mosaic.ja_cl)   = 1.e-9*aer_liquid(mosaic.icl_a) /water_a;

    mc(mosaic.jc_h)    = mH;
    mc(mosaic.jc_ca)   = 1.e-9*aer_liquid(mosaic.ica_a) /water_a;
    mc(mosaic.jc_nh4)  = 1.e-9*aer_liquid(mosaic.inh4_a)/water_a;
    mc(mosaic.jc_na)   = 1.e-9*aer_liquid(mosaic.ina_a) /water_a;

    // update the following activities
    activity(mosaic.jhcl)   = mc(mosaic.jc_h)  *ma(mosaic.ja_cl) *
                              ats<real_type>::pow(gam(mosaic.jhcl), 2.);
    activity(mosaic.jhno3)  = mc(mosaic.jc_h)  *ma(mosaic.ja_no3)*
                              ats<real_type>::pow(gam(mosaic.jhno3), 2.);
    activity(mosaic.jnh4cl) = mc(mosaic.jc_nh4)*ma(mosaic.ja_cl) *
                              ats<real_type>::pow(gam(mosaic.jnh4cl), 2.);

    // also update xyz(jtotal)
    aer_total(mosaic.icl_a) = aer_liquid(mosaic.icl_a) + aer_solid(mosaic.icl_a);

    electrolyte_total(mosaic.jhcl) = electrolyte_liquid(mosaic.jhcl);

    return;
  } // equilibrate_hcl

  KOKKOS_INLINE_FUNCTION static
  void equilibrate_hno3(const MosaicModelData<DeviceType>& mosaic,
                        const real_type_1d_view_type& Keq_ll,
                        const real_type_1d_view_type& Keq_gl,
                        const real_type& water_a,
                        const real_type_1d_view_type& gam,
                        const real_type_1d_view_type& aer_solid,
                        const real_type_1d_view_type& aer_liquid,
                        const real_type_1d_view_type& aer_total,
                        const real_type_1d_view_type& gas,
                        const real_type_1d_view_type& total_species,
                        real_type& tot_cl_in,
                        const real_type_1d_view_type& electrolyte_liquid,
                        const real_type_1d_view_type& electrolyte_total,
                        real_type& electrolyte_sum_liquid,
                        const real_type_1d_view_type& epercent_liquid,
                        real_type& aer_sum_liquid,
                        const real_type_1d_view_type& aer_percent_liquid,
                        const real_type_1d_view_type& ma,
                        const real_type_1d_view_type& mc,
                        const real_type_1d_view_type& activity,
                        const real_type_1d_view_type& store) {

    real_type a, aerH, aerHSO4, aerSO4, b, c, dum, Kdash_hno3, mH, Tno3, W, Z;

    aerSO4  = ma(mosaic.ja_so4) *water_a*1.e+9;
    aerHSO4 = ma(mosaic.ja_hso4)*water_a*1.e+9;

    Tno3 = aer_liquid(mosaic.ino3_a) + gas(mosaic.ihno3_g); // nmol/m^3(air)
    Kdash_hno3 = Keq_gl(2)*1.e+18/ats<real_type>::pow(gam(mosaic.jhno3), 2.); // (nmol^2/kg^2)/(nmol/m^3(air))
    Z = (    aer_liquid(mosaic.ina_a)  +   // nmol/m^3(air)
             aer_liquid(mosaic.inh4_a) +
         2.0*aer_liquid(mosaic.ica_a) ) -
        (2.0*aerSO4  +
             aerHSO4 +
             aer_liquid(mosaic.icl_a) );

    W = water_a; // kg/m^3(air)

    Kdash_hno3 = Keq_gl(2)*1.e+18/ats<real_type>::pow(gam(mosaic.jhno3), 2.); // (nmol^2/kg^2)/(nmol/m^3(air))
    a = 1.0;
    b = ((Kdash_hno3*W) + (Z/W))*1.e-9;
    c = Kdash_hno3*(Z - Tno3)*1.e-18;

    dum = ((b*b) - (4.0*a*c));
    if (dum < 0.0) return; // no real root

    if (c < 0.0) {
      quadratic(a, b, c, mH); // mol/kg(water)
      aerH = mH*W*1.e+9;
      aer_liquid(mosaic.ino3_a) = ((aerH) + (Z));
    } else {
      mH = ats<real_type>::sqrt(Keq_ll(2));
    }

    form_electrolytes(mosaic, mosaic.jliquid,
                      aer_liquid, aer_solid, aer_liquid, aer_total, gas, store,
                      electrolyte_liquid, total_species, tot_cl_in,
                      electrolyte_sum_liquid, epercent_liquid, aer_sum_liquid, aer_percent_liquid);

    // update gas phase concentration
    gas(mosaic.ihno3_g) = ((Tno3) - (aer_liquid(mosaic.ino3_a)));

    // update the following molalities
    ma(mosaic.ja_so4)  = 1.e-9*aerSO4/water_a;
    ma(mosaic.ja_hso4) = 1.e-9*aerHSO4/water_a;
    ma(mosaic.ja_no3)  = 1.e-9*aer_liquid(mosaic.ino3_a)/water_a;
    ma(mosaic.ja_cl)   = 1.e-9*aer_liquid(mosaic.icl_a) /water_a;

    mc(mosaic.jc_h)    = mH;
    mc(mosaic.jc_ca)   = 1.e-9*aer_liquid(mosaic.ica_a) /water_a;
    mc(mosaic.jc_nh4)  = 1.e-9*aer_liquid(mosaic.inh4_a)/water_a;
    mc(mosaic.jc_na)   = 1.e-9*aer_liquid(mosaic.ina_a) /water_a;

    // update the following activities
    activity(mosaic.jhcl)    = mc(mosaic.jc_h)  *ma(mosaic.ja_cl) *
                               ats<real_type>::pow(gam(mosaic.jhcl), 2.);
    activity(mosaic.jhno3)   = mc(mosaic.jc_h)  *ma(mosaic.ja_no3)*
                               ats<real_type>::pow(gam(mosaic.jhno3), 2.);
    activity(mosaic.jnh4no3) = mc(mosaic.jc_nh4)*ma(mosaic.ja_no3)*
                               ats<real_type>::pow(gam(mosaic.jnh4no3), 2.);

    // also update xyz(jtotal)
    aer_total(mosaic.ino3_a) = aer_liquid(mosaic.ino3_a) + aer_solid(mosaic.ino3_a);

    electrolyte_total(mosaic.jhno3) = electrolyte_liquid(mosaic.jhno3);

    return;
  } // equilibrate_hno3

  KOKKOS_INLINE_FUNCTION static
  void equilibrate_hcl_and_hno3(const MosaicModelData<DeviceType>& mosaic,
                                const real_type_1d_view_type& Keq_ll,
                                const real_type_1d_view_type& Keq_gl,
                                const real_type& water_a,
                                const real_type_1d_view_type& gam,
                                const real_type_1d_view_type& aer_solid,
                                const real_type_1d_view_type& aer_liquid,
                                const real_type_1d_view_type& aer_total,
                                const real_type_1d_view_type& gas,
                                const real_type_1d_view_type& total_species,
                                real_type& tot_cl_in,
                                const real_type_1d_view_type& electrolyte_liquid,
                                const real_type_1d_view_type& electrolyte_total,
                                real_type& electrolyte_sum_liquid,
                                const real_type_1d_view_type& epercent_liquid,
                                real_type& aer_sum_liquid,
                                const real_type_1d_view_type& aer_percent_liquid,
                                const real_type_1d_view_type& ma,
                                const real_type_1d_view_type& mc,
                                const real_type_1d_view_type& activity,
                                const real_type_1d_view_type& store) {

    real_type aerH, aerHSO4, aerSO4, Kdash_hcl, Kdash_hno3,
              mH, p, q, r, Tcl, Tno3, W, Z;

    aerSO4  = ma(mosaic.ja_so4) *water_a*1.e+9;
    aerHSO4 = ma(mosaic.ja_hso4)*water_a*1.e+9;

    Tcl  = aer_liquid(mosaic.icl_a)  + gas(mosaic.ihcl_g);  // nmol/m^3(air)
    Tno3 = aer_liquid(mosaic.ino3_a) + gas(mosaic.ihno3_g); // nmol/m^3(air)

    Kdash_hcl  = Keq_gl(3)*1.e+18/ats<real_type>::pow(gam(mosaic.jhcl), 2.);  // (nmol^2/kg^2)/(nmol/m^3(air))
    Kdash_hno3 = Keq_gl(2)*1.e+18/ats<real_type>::pow(gam(mosaic.jhno3), 2.); // (nmol^2/kg^2)/(nmol/m^3(air))

    Z = (    aer_liquid(mosaic.ina_a)  +   // nmol/m^3(air)
             aer_liquid(mosaic.inh4_a) +
         2.0*aer_liquid(mosaic.ica_a) ) -
        (2.0*aerSO4 + aerHSO4 );

    W = water_a;

    Kdash_hcl  = Keq_gl(3)*1.e+18/ats<real_type>::pow(gam(mosaic.jhcl), 2.);  // (nmol^2/kg^2)/(nmol/m^3(air))
    Kdash_hno3 = Keq_gl(2)*1.e+18/ats<real_type>::pow(gam(mosaic.jhno3), 2.); // (nmol^2/kg^2)/(nmol/m^3(air))

    p = (Z/W + W*(Kdash_hcl + Kdash_hno3))*1.e-9;

    q = 1.e-18*Kdash_hcl*Kdash_hno3*ats<real_type>::pow(W, 2.) +
        1.e-18*Z*(Kdash_hcl + Kdash_hno3) -
        1.e-18*Kdash_hcl*Tcl -
        1.e-18*Kdash_hno3*Tno3;

    r = 1.e-18*Kdash_hcl*Kdash_hno3*W*(Z - Tcl - Tno3)*1.e-9;

    cubic(p, q, r, mH);

    if (mH > 0.0) {
      aerH = mH*W*1.e+9;
      aer_liquid(mosaic.ino3_a) = Kdash_hno3*W*W*Tno3/
                                  (aerH + Kdash_hno3*W*W);
      aer_liquid(mosaic.icl_a)  = Kdash_hcl*W*W*Tcl/
                                  (aerH + Kdash_hcl*W*W);
    } else {
      mH = ats<real_type>::sqrt(Keq_ll(2));
    }

    form_electrolytes(mosaic, mosaic.jliquid,
                      aer_liquid, aer_solid, aer_liquid, aer_total, gas, store,
                      electrolyte_liquid, total_species, tot_cl_in,
                      electrolyte_sum_liquid, epercent_liquid, aer_sum_liquid, aer_percent_liquid);

    // update gas phase concentration
    gas(mosaic.ihno3_g) = ((Tno3) - (aer_liquid(mosaic.ino3_a)));
    gas(mosaic.ihcl_g)  = ((Tcl)  - (aer_liquid(mosaic.icl_a)));

    // update the following molalities
    ma(mosaic.ja_so4)  = 1.e-9*aerSO4/water_a;
    ma(mosaic.ja_hso4) = 1.e-9*aerHSO4/water_a;
    ma(mosaic.ja_no3)  = 1.e-9*aer_liquid(mosaic.ino3_a)/water_a;
    ma(mosaic.ja_cl)   = 1.e-9*aer_liquid(mosaic.icl_a) /water_a;

    mc(mosaic.jc_h)    = mH;
    mc(mosaic.jc_ca)   = 1.e-9*aer_liquid(mosaic.ica_a) /water_a;
    mc(mosaic.jc_nh4)  = 1.e-9*aer_liquid(mosaic.inh4_a)/water_a;
    mc(mosaic.jc_na)   = 1.e-9*aer_liquid(mosaic.ina_a) /water_a;

    // update the following activities
    activity(mosaic.jhcl)    = mc(mosaic.jc_h)  *ma(mosaic.ja_cl) *
                               ats<real_type>::pow(gam(mosaic.jhcl), 2.);
    activity(mosaic.jhno3)   = mc(mosaic.jc_h)  *ma(mosaic.ja_no3)*
                               ats<real_type>::pow(gam(mosaic.jhno3), 2.);
    activity(mosaic.jnh4no3) = mc(mosaic.jc_nh4)*ma(mosaic.ja_no3)*
                               ats<real_type>::pow(gam(mosaic.jnh4no3), 2.);
    activity(mosaic.jnh4cl)  = mc(mosaic.jc_nh4)*ma(mosaic.ja_cl) *
                               ats<real_type>::pow(gam(mosaic.jnh4cl), 2.);

    // also update xyz(jtotal)
    aer_total(mosaic.icl_a)  = aer_liquid(mosaic.icl_a)  + aer_solid(mosaic.icl_a);
    aer_total(mosaic.ino3_a) = aer_liquid(mosaic.ino3_a) + aer_solid(mosaic.ino3_a);

    electrolyte_total(mosaic.jhno3) = electrolyte_liquid(mosaic.jhno3);
    electrolyte_total(mosaic.jhcl)  = electrolyte_liquid(mosaic.jhcl);

    return;
  } // equilibrate_hcl_and_hno3

  KOKKOS_INLINE_FUNCTION static
  void degas_solid_nh4no3(const MosaicModelData<DeviceType>& mosaic,
                          const real_type_1d_view_type& gas,
                          const real_type_1d_view_type& Keq_sg,
                          const real_type_1d_view_type& electrolyte_solid,
                          const real_type_1d_view_type& aer_solid,
                          const real_type_1d_view_type& aer_liquid,
                          const real_type_1d_view_type& aer_total) {

    real_type a = 1.0;
    real_type b = gas(mosaic.inh3_g) + gas(mosaic.ihno3_g);
    real_type c = gas(mosaic.inh3_g)*gas(mosaic.ihno3_g) - Keq_sg(0);
    real_type xgas = 0.0;
    quadratic(a, b, c, xgas);

    if (xgas >= electrolyte_solid(mosaic.jnh4no3)) {
      gas(mosaic.inh3_g) = gas(mosaic.inh3_g) + electrolyte_solid(mosaic.jnh4no3);
      gas(mosaic.ihno3_g)= gas(mosaic.ihno3_g) + electrolyte_solid(mosaic.jnh4no3);
      aer_solid(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) - electrolyte_solid(mosaic.jnh4no3);
      aer_solid(mosaic.ino3_a) = aer_solid(mosaic.ino3_a) - electrolyte_solid(mosaic.jnh4no3);
    } else { // degas only xgas amount of nh4no3
      gas(mosaic.inh3_g) = gas(mosaic.inh3_g)  + xgas;
      gas(mosaic.ihno3_g)= gas(mosaic.ihno3_g) + xgas;
      aer_solid(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) - xgas;
      aer_solid(mosaic.ino3_a) = aer_solid(mosaic.ino3_a) - xgas;
    }

    // update jtotal
    aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    aer_total(mosaic.ino3_a) = aer_solid(mosaic.ino3_a) + aer_liquid(mosaic.ino3_a);
  } // degas_solid_nh4no3

  KOKKOS_INLINE_FUNCTION static
  void degas_solid_nh4cl(const MosaicModelData<DeviceType>& mosaic,
                         const real_type_1d_view_type& gas,
                         const real_type_1d_view_type& Keq_sg,
                         const real_type_1d_view_type& electrolyte_solid,
                         const real_type_1d_view_type& aer_solid,
                         const real_type_1d_view_type& aer_liquid,
                         const real_type_1d_view_type& aer_total) {
  
    real_type a = 1.0;
    real_type b = gas(mosaic.inh3_g) + gas(mosaic.ihcl_g);
    real_type c = gas(mosaic.inh3_g)*gas(mosaic.ihcl_g) - Keq_sg(1);
    real_type xgas = 0.0;
    quadratic(a, b, c, xgas);

    if (xgas >= electrolyte_solid(mosaic.jnh4cl)) {
      gas(mosaic.inh3_g) = gas(mosaic.inh3_g) + electrolyte_solid(mosaic.jnh4cl);
      gas(mosaic.ihcl_g)= gas(mosaic.ihcl_g) + electrolyte_solid(mosaic.jnh4cl);
      aer_solid(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) - electrolyte_solid(mosaic.jnh4cl);
      aer_solid(mosaic.icl_a) = aer_solid(mosaic.icl_a) - electrolyte_solid(mosaic.jnh4cl);
    } else { // degas only xgas amount of nh4cl
      gas(mosaic.inh3_g) = gas(mosaic.inh3_g)  + xgas;
      gas(mosaic.ihcl_g)= gas(mosaic.ihcl_g) + xgas;
      aer_solid(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) - xgas;
      aer_solid(mosaic.icl_a) = aer_solid(mosaic.icl_a) - xgas;
    }

    // update jtotal
    aer_total(mosaic.inh4_a) = aer_solid(mosaic.inh4_a) + aer_liquid(mosaic.inh4_a);
    aer_total(mosaic.icl_a) = aer_solid(mosaic.icl_a) + aer_liquid(mosaic.icl_a);
  } // degas_solid_nh4cl

  KOKKOS_INLINE_FUNCTION static
  void aerosolmtc(const MosaicModelData<DeviceType>& mosaic,
                  const real_type T_K,
                  const real_type P_atm,
                  const real_type jaerosolstate,
                  const real_type_1d_view_type& aer_total,
                  const real_type water_a,
                  const real_type num_a,
                  const real_type_1d_view_type& kg,
                  const real_type_1d_view_type& Dg,
                  const real_type_1d_view_type& freepath,
                  real_type& mass_dry_a, real_type& vol_dry_a,
                  real_type& mass_wet_a, real_type& vol_wet_a,
                  real_type& dens_dry_a, real_type& dens_wet_a,
                  real_type& Dp_dry_a,   real_type& Dp_wet_a,
                  real_type& area_dry_a, real_type& area_wet_a) {

    auto mw_vol_g_view  = mosaic.mw_vol_g.template view<DeviceType>();
    auto v_molar_g_view = mosaic.v_molar_g.template view<DeviceType>();
    auto accom_g_view   = mosaic.accom_g.template view<DeviceType>();

    for (ordinal_type iv = 0; iv < mosaic.ngas_ioa; ++iv) {
      real_type speed, gas_diff;
      mean_molecular_speed(T_K, mw_vol_g_view(iv), speed);
      gas_diffusivity(T_K, P_atm, mw_vol_g_view(iv), v_molar_g_view(iv), gas_diff);
      Dg(iv)       = gas_diff;
      freepath(iv) = 3.0 * Dg(iv) / speed;
    }

    for (ordinal_type iv = mosaic.iaro1_g; iv < mosaic.ngas_volatile; ++iv) {
      real_type speed;
      mean_molecular_speed(T_K, mw_vol_g_view(iv), speed);
      Dg(iv)       = 0.1;
      freepath(iv) = 3.0 * Dg(iv) / speed;
    }

    if (static_cast<ordinal_type>(jaerosolstate) == mosaic.no_aerosol) {
      for (ordinal_type iv = 0; iv < mosaic.ngas_volatile; ++iv)
        kg(iv) = 0.0;
      return;
    }

    calc_dry_n_wet_aerosol_props(mosaic, aer_total, water_a, num_a, jaerosolstate,
                                 mass_dry_a, vol_dry_a, mass_wet_a, vol_wet_a,
                                 dens_dry_a, dens_wet_a, Dp_dry_a, Dp_wet_a,
                                 area_dry_a, area_wet_a);

    const real_type cdum = 6.283185 * Dp_wet_a * num_a;
    for (ordinal_type iv = 0; iv < mosaic.ngas_volatile; ++iv) {
      const real_type Kn = 2.0 * freepath(iv) / Dp_wet_a;
      real_type Fkn;
      fuchs_sutugin(Kn, accom_g_view(iv), Fkn);
      kg(iv) = cdum * Dg(iv) * Fkn;
    }
  } // aerosolmtc

  KOKKOS_INLINE_FUNCTION static
  void aerosol_phase_state(const MosaicModelData<DeviceType>& mosaic,
                           const real_type_1d_view_type& aer_liquid,
                           const real_type_1d_view_type& aer_solid,
                           const real_type_1d_view_type& aer_total,
                           const real_type_1d_view_type& electrolyte_solid,
                           const real_type_1d_view_type& electrolyte_liquid,
                           const real_type_1d_view_type& electrolyte_total,
                           const real_type_1d_view_type& epercent_liquid,
                           const real_type_1d_view_type& epercent_solid,
                           const real_type_1d_view_type& epercent_total,
                           const real_type_1d_view_type& Keq_sl,
                           const real_type_1d_view_type& Keq_ll,
                           const real_type_2d_view_type& log_gamZ,
                           const real_type_1d_view_type& MDRH_T,
                           real_type& jaerosolstate,
                           real_type& jphase,
                           real_type& jhyst_leg,
                           real_type& aH2O_a,
                           real_type& water_a,
                           real_type& mass_dry_a,
                           real_type& vol_dry_a,
                           real_type& mass_wet_a,
                           real_type& vol_wet_a,
                           real_type& growth_factor,
                           const real_type_1d_view_type& jsalt_present,
                           const real_type_1d_view_type& hsalt,
                           const real_type_1d_view_type& phi_salt,
                           const real_type_1d_view_type& phi_salt_old,
                           const real_type_1d_view_type& phi_bar,
                           const real_type_1d_view_type& alpha_salt,
                           const real_type_1d_view_type& sat_ratio,
                           const real_type_1d_view_type& flux_sl,
                           const real_type_1d_view_type& frac_salt_solid,
                           const real_type_1d_view_type& frac_salt_liq,
                           const real_type_1d_view_type& eleliquid,
                           const real_type_1d_view_type& store,
                           const real_type_1d_view_type& na,
                           const real_type_1d_view_type& nc,
                           const real_type_1d_view_type& xeq_a,
                           const real_type_1d_view_type& xeq_c,
                           const real_type_1d_view_type& na_Ma,
                           const real_type_1d_view_type& nc_Mc,
                           const real_type_1d_view_type& aer_percent,
                           const real_type_1d_view_type& molalities,
                           const real_type_1d_view_type& xmol,
                           const real_type_1d_view_type& ma,
                           const real_type_1d_view_type& mc_view,
                           const real_type_1d_view_type& log_gam,
                           const real_type_1d_view_type& gam,
                           const real_type_1d_view_type& activity,
                           const real_type_1d_view_type& tau_p,
                           const real_type_1d_view_type& tau_d,
                           real_type& electrolyte_sum_solid,
                           real_type& electrolyte_sum_liq,
                           real_type& aer_sum,
                           real_type& kelvin,
                           const real_type_1d_view_type& kel,
                           const real_type& num_a,
                           real_type& sigma_soln,
                           real_type& DpmV,
                           real_type& volume_a,
                           real_type& water_a_up,
                           const real_type& sigma_water,
                           const real_type& T_K,
                           const real_type& RH_pc) {

    auto mw_aer_mac   = mosaic.mw_aer_mac.template view<DeviceType>();
    auto dens_aer_mac = mosaic.dens_aer_mac.template view<DeviceType>();
    auto partial_molar_vol = mosaic.partial_molar_vol.template view<DeviceType>();

    aH2O_a = RH_pc * 0.01;
    kelvin  = 1.0;
    for (ordinal_type iv = 0; iv < mosaic.ngas_volatile; ++iv) {
      kel(iv) = 1.0;
    }

    const real_type kelvin_toler = (RH_pc <= 99.0) ? 1.0e-4 : 1.0e-8;

    // grouped as in MOSAIC: (anions) - (cations)
    real_type aer_H = (2.0*aer_total(mosaic.iso4_a) +
                           aer_total(mosaic.ino3_a) +
                           aer_total(mosaic.icl_a)  +
                           aer_total(mosaic.imsa_a) +
                       2.0*aer_total(mosaic.ico3_a)) -
                      (2.0*aer_total(mosaic.ica_a)  +
                           aer_total(mosaic.ina_a)  +
                           aer_total(mosaic.inh4_a));
    aer_H = max(aer_H, 0.0);

    mass_dry_a = 0.0;
    vol_dry_a  = 0.0;
    for (ordinal_type iaer = 0; iaer < mosaic.naer; ++iaer) {
      mass_dry_a += aer_total(iaer) * mw_aer_mac(iaer); // ng/m^3(air)
      vol_dry_a  += aer_total(iaer) * mw_aer_mac(iaer) / dens_aer_mac(iaer); // ncc/m^3(air)
    }
    mass_dry_a = (mass_dry_a + aer_H) * 1.0e-15; // g/cc(air)
    vol_dry_a  = (vol_dry_a  + aer_H) * 1.0e-15; // cc(aer)/cc(air) or m^3/m^3(air)

    mass_wet_a = mass_dry_a + water_a * 1.0e-3; // g/cc(air)
    vol_wet_a  = vol_dry_a  + water_a * 1.0e-3; // cc(aer)/cc(air) or m^3/m^3(air)

    // water uptake at reference RH (60%)
    aerosol_water_up(mosaic, electrolyte_total, water_a_up); // for hysteresis curve determination

    for (ordinal_type iter_kelvin = 1; iter_kelvin < 100; ++iter_kelvin) {

      // binary molalities at current aH2O_a
      for (ordinal_type je = 0; je < mosaic.nelectrolyte; ++je) {
        real_type mol = 0.0;
        bin_molality(mosaic, je, aH2O_a, mol);
        molalities(je) = mol;
      }

      MESA(mosaic,
           aer_liquid, aer_solid, aer_total,
           electrolyte_solid, electrolyte_liquid, electrolyte_total,
           epercent_liquid, epercent_solid, epercent_total,
           Keq_sl, Keq_ll, log_gamZ, MDRH_T,
           jaerosolstate, jphase, jhyst_leg,
           aH2O_a, water_a,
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
           electrolyte_sum_solid, electrolyte_sum_liq, aer_sum);

      if (static_cast<ordinal_type>(jaerosolstate) == mosaic.all_solid) return;

      // new wet mass and wet volume
      mass_wet_a = mass_dry_a + water_a * 1.0e-3; // g/cc(air)
      vol_wet_a  = vol_dry_a  + water_a * 1.0e-3; // cc(aer)/cc(air) or m^3/m^3(air)

      calculate_kelvin(vol_wet_a, num_a, aH2O_a, sigma_water, T_K,
                       volume_a, DpmV, sigma_soln, kelvin);

      real_type aH2O_a_new = RH_pc*0.01 / kelvin;
      real_type rel_err = ats<real_type>::abs((aH2O_a_new - aH2O_a) / aH2O_a);
      if (rel_err <= kelvin_toler) break;

      aH2O_a = aH2O_a_new;
    }

    if (static_cast<ordinal_type>(jaerosolstate) == mosaic.all_liquid) {
      jhyst_leg = static_cast<real_type>(mosaic.jhyst_up);
    }

    // now compute kelvin effect terms for condensing species (nh3, hno3, and hcl)
    for (ordinal_type iv = 0; iv < mosaic.ngas_volatile; ++iv) {
      real_type term = 4.0*sigma_soln*partial_molar_vol(iv) / (8.3144e7*T_K*DpmV);
      kel(iv) = 1.0 + term*(1.0 + 0.5*term*(1.0 + term/3.0));
    }
  } // aerosol_phase_state

  KOKKOS_INLINE_FUNCTION static
  void ASTEM_non_volatiles_gas(const MosaicModelData<DeviceType>& mosaic,
                               const real_type& dtchem,
                               const real_type& sumkg_h2so4,
                               const real_type& sumkg_msa,
                               const real_type& sumkg_nh3,
                               const real_type& sumkg_hno3,
                               const real_type& sumkg_hcl,
                               const real_type_1d_view_type& gas, // ngas_volatile, in/out
                               real_type& delta_h2so4,
                               real_type& delta_tmsa,
                               real_type& delta_nh3,
                               real_type& delta_hno3,
                               real_type& delta_hcl) {

    if (gas(mosaic.ih2so4_g) > 1.0e-14) {
      const real_type decay_h2so4 = ats<real_type>::exp(-sumkg_h2so4*dtchem);
      delta_h2so4 = gas(mosaic.ih2so4_g)*(1.0 - decay_h2so4);
      gas(mosaic.ih2so4_g) = gas(mosaic.ih2so4_g)*decay_h2so4;
    } else {
      delta_h2so4 = 0.0;
    }

    if (gas(mosaic.imsa_g) > 1.0e-14) {
      const real_type decay_msa = ats<real_type>::exp(-sumkg_msa*dtchem);
      delta_tmsa = gas(mosaic.imsa_g)*(1.0 - decay_msa);
      gas(mosaic.imsa_g) = gas(mosaic.imsa_g)*decay_msa;
    } else {
      delta_tmsa = 0.0;
    }

    delta_nh3  = gas(mosaic.inh3_g) *(1.0 - ats<real_type>::exp(-sumkg_nh3*dtchem));
    delta_hno3 = gas(mosaic.ihno3_g)*(1.0 - ats<real_type>::exp(-sumkg_hno3*dtchem));
    delta_hcl  = gas(mosaic.ihcl_g) *(1.0 - ats<real_type>::exp(-sumkg_hcl*dtchem));
  } // ASTEM_non_volatiles_gas

  KOKKOS_INLINE_FUNCTION static
  void ASTEM_non_volatiles(const MosaicModelData<DeviceType>& mosaic,
                           const real_type& jaerosolstate,
                           const real_type_1d_view_type& kg,
                           const real_type_1d_view_type& epercent_total,
                           const real_type_1d_view_type& aer_total,
                           const real_type& sumkg_h2so4,
                           const real_type& sumkg_msa,
                           const real_type& sumkg_nh3,
                           const real_type& sumkg_hno3,
                           const real_type& sumkg_hcl,
                           const real_type& delta_h2so4,
                           const real_type& delta_tmsa,
                           const real_type& delta_nh3,
                           const real_type& delta_hno3,
                           const real_type& delta_hcl,
                           real_type& delta_nh3_max,
                           real_type& delta_hno3_max,
                           real_type& delta_hcl_max,
                           real_type& delta_nh4) {

    const bool has_aerosol =
    static_cast<ordinal_type>(jaerosolstate) != mosaic.no_aerosol;

    real_type delta_so4 = 0.0;
    if (has_aerosol && delta_h2so4 > 0.0) {
      delta_so4 = delta_h2so4*kg(mosaic.ih2so4_g)/sumkg_h2so4;
      aer_total(mosaic.iso4_a) = aer_total(mosaic.iso4_a) + delta_so4;
    }

    real_type delta_msa = 0.0;
    if (has_aerosol && delta_tmsa > 0.0) {
      delta_msa = delta_tmsa*kg(mosaic.imsa_g)/sumkg_msa;
      aer_total(mosaic.imsa_a) = aer_total(mosaic.imsa_a) + delta_msa;
    }

    if (has_aerosol) {
      delta_nh3_max  = delta_nh3 *kg(mosaic.inh3_g) /sumkg_nh3;
      delta_hno3_max = delta_hno3*kg(mosaic.ihno3_g)/sumkg_hno3;
      delta_hcl_max  = delta_hcl *kg(mosaic.ihcl_g) /sumkg_hcl;
    }

    delta_nh4 = 0.0;
    if (delta_h2so4 == 0.0 && delta_tmsa == 0.0) return;

    if (epercent_total(mosaic.jnacl)  == 0.0 &&
        epercent_total(mosaic.jcacl2) == 0.0 &&
        epercent_total(mosaic.jnano3) == 0.0 &&
        epercent_total(mosaic.jcano3) == 0.0 &&
        epercent_total(mosaic.jcaco3) == 0.0 &&
        has_aerosol) {
      delta_nh4 = min(2.0*delta_so4 + delta_msa, delta_nh3_max);
      aer_total(mosaic.inh4_a) = aer_total(mosaic.inh4_a) + delta_nh4;
    }
  } // ASTEM_non_volatiles

  //--------------------------------------------------------------------
  // part of ASTEM: condenses h2so4, msa, and nh3 (analytical solution)
  //
  // The whole MOSAIC routine, built around the two pieces above. Every thread of
  // the team calls it. Per-particle arrays are (nbin_a, n). tot_cl_in is shared.
  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void ASTEM_non_volatiles(const MemberType& member,
                           const MosaicModelData<DeviceType>& mosaic,
                           const ordinal_type& nbin_a,
                           const real_type& dtchem,
                           const real_type& sigma_water,
                           const real_type& T_K,
                           const real_type& RH_pc,
                           const real_type_1d_view_type& Keq_ll,                 // (nrxn_aer_ll)
                           const real_type_1d_view_type& Keq_sl,                 // (nrxn_aer_sl)
                           const real_type_2d_view_type& log_gamZ,               // (nelectrolyte, nelectrolyte)
                           const real_type_1d_view_type& MDRH_T,                 // (63)
                           const real_type_1d_view_type& gas,                    // (ngas_volatile)
                           const real_type_1d_view_type& total_species,          // (ngas_volatile)
                           real_type& tot_cl_in,
                           const real_type_2d_view_type& kg,                     // (nbin_a, ngas_volatile)
                           const real_type_2d_view_type& kel,                    // (nbin_a, ngas_volatile)
                           const real_type_1d_view_type& delta_nh3_max,          // (nbin_a)
                           const real_type_1d_view_type& delta_hno3_max,         // (nbin_a)
                           const real_type_1d_view_type& delta_hcl_max,          // (nbin_a)
                           const real_type_2d_view_type& aer_solid,              // (nbin_a, naer)
                           const real_type_2d_view_type& aer_liquid,             // (nbin_a, naer)
                           const real_type_2d_view_type& aer_total,              // (nbin_a, naer)
                           const real_type_2d_view_type& electrolyte_solid,      // (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& electrolyte_liquid,     // (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& electrolyte_total,      // (nbin_a, nelectrolyte)
                           const real_type_1d_view_type& electrolyte_sum_solid,  // (nbin_a)
                           const real_type_1d_view_type& electrolyte_sum_liquid, // (nbin_a)
                           const real_type_1d_view_type& electrolyte_sum_total,  // (nbin_a)
                           const real_type_2d_view_type& epercent_solid,         // (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& epercent_liquid,        // (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& epercent_total,         // (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& ma,                     // (nbin_a, nanion)
                           const real_type_2d_view_type& mc,                     // (nbin_a, ncation)
                           const real_type_2d_view_type& gam,                    // (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& activity,               // (nbin_a, nelectrolyte)
                           const real_type_1d_view_type& jaerosolstate,          // (nbin_a)
                           const real_type_1d_view_type& jphase,                 // (nbin_a)
                           const real_type_1d_view_type& jhyst_leg,              // (nbin_a)
                           const real_type_1d_view_type& aH2O_a,                 // (nbin_a)
                           const real_type_1d_view_type& water_a,                // (nbin_a)
                           const real_type_1d_view_type& mass_dry_a,             // (nbin_a)
                           const real_type_1d_view_type& vol_dry_a,              // (nbin_a)
                           const real_type_1d_view_type& mass_wet_a,             // (nbin_a)
                           const real_type_1d_view_type& vol_wet_a,              // (nbin_a)
                           const real_type_1d_view_type& growth_factor,          // (nbin_a)
                           const real_type_1d_view_type& num_a,                  // (nbin_a)
                           const real_type_1d_view_type& kelvin,                 // (nbin_a)
                           const real_type_1d_view_type& sigma_soln,             // (nbin_a)
                           const real_type_1d_view_type& DpmV,                   // (nbin_a)
                           const real_type_1d_view_type& volume_a,               // (nbin_a)
                           const real_type_1d_view_type& water_a_up,             // (nbin_a)
                           const real_type_1d_view_type& delta_nh4,              // work (nbin_a)
                           const real_type_2d_view_type& store,                  // work (nbin_a, naer)
                           const real_type_2d_view_type& aer_percent,            // work (nbin_a, naer)
                           const real_type_2d_view_type& na,                     // work (nbin_a, nanion)
                           const real_type_2d_view_type& nc,                     // work (nbin_a, ncation)
                           const real_type_2d_view_type& xeq_a,                  // work (nbin_a, nanion)
                           const real_type_2d_view_type& xeq_c,                  // work (nbin_a, ncation)
                           const real_type_2d_view_type& na_Ma,                  // work (nbin_a, nanion)
                           const real_type_2d_view_type& nc_Mc,                  // work (nbin_a, ncation)
                           const real_type_2d_view_type& molalities,             // work (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& xmol,                   // work (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& log_gam,                // work (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& jsalt_present,          // work (nbin_a, nsalt)
                           const real_type_2d_view_type& hsalt,                  // work (nbin_a, nsalt)
                           const real_type_2d_view_type& phi_salt,               // work (nbin_a, nsalt)
                           const real_type_2d_view_type& phi_salt_old,           // work (nbin_a, nsalt)
                           const real_type_2d_view_type& phi_bar,                // work (nbin_a, nsalt)
                           const real_type_2d_view_type& alpha_salt,             // work (nbin_a, nsalt)
                           const real_type_2d_view_type& sat_ratio,              // work (nbin_a, nsalt)
                           const real_type_2d_view_type& flux_sl,                // work (nbin_a, nsalt)
                           const real_type_2d_view_type& frac_salt_solid,        // work (nbin_a, nsalt)
                           const real_type_2d_view_type& frac_salt_liq,          // work (nbin_a, nsalt)
                           const real_type_2d_view_type& eleliquid,              // work (nbin_a, nelectrolyte)
                           const real_type_2d_view_type& tau_p,                  // work (nbin_a, nsalt)
                           const real_type_2d_view_type& tau_d,                  // work (nbin_a, nsalt)
                           const real_type_2d_view_type& gas_bin,                // work (nbin_a, ngas_volatile)
                           const real_type_2d_view_type& total_species_bin,      // work (nbin_a, ngas_volatile)
                           const real_type_2d_view_type& hcl_net,                // work (nbin_a, 3); column 0 is used
                           const real_type_1d_view_type& aer_sum) {              // work (nbin_a)

    // local variables
    // (MOSAIC's sumkg_* are module variables, but only this routine uses them)
    real_type sumkg_h2so4 = 0.0, sumkg_msa = 0.0, sumkg_nh3 = 0.0, sumkg_hno3 = 0.0, sumkg_hcl = 0.0;
    real_type delta_h2so4 = 0.0, delta_tmsa = 0.0, delta_nh3 = 0.0, delta_hno3 = 0.0, delta_hcl = 0.0;
    ordinal_type iupdate_phase_state = 0;

    const auto row = [](const real_type_2d_view_type& v, const ordinal_type ibin) {
      return Kokkos::subview(v, ibin, Kokkos::ALL());
    };

    // every thread adds the particles in MOSAIC's order, so every thread gets MOSAIC's sums
    for (ordinal_type ibin = 0; ibin < nbin_a; ++ibin) {
      sumkg_h2so4 = sumkg_h2so4 + kg(ibin, mosaic.ih2so4_g);
      sumkg_msa   = sumkg_msa   + kg(ibin, mosaic.imsa_g);
      sumkg_nh3   = sumkg_nh3   + kg(ibin, mosaic.inh3_g);
      sumkg_hno3  = sumkg_hno3  + kg(ibin, mosaic.ihno3_g);
      sumkg_hcl   = sumkg_hcl   + kg(ibin, mosaic.ihcl_g);
    }

    // integrate h2so4 and msa condensation analytically, and
    // compute max allowable nh3, hno3, and hcl condensation
    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      ASTEM_non_volatiles_gas(mosaic, dtchem, sumkg_h2so4, sumkg_msa, sumkg_nh3, sumkg_hno3, sumkg_hcl,
                              gas, delta_h2so4, delta_tmsa, delta_nh3, delta_hno3, delta_hcl);
    });
    // every thread gets the values the single computed
    member.team_broadcast(delta_h2so4, 0);
    member.team_broadcast(delta_tmsa, 0);
    member.team_broadcast(delta_nh3, 0);
    member.team_broadcast(delta_hno3, 0);
    member.team_broadcast(delta_hcl, 0);

    // distribute delta_h2so4 and delta_tmsa to each bin, compute max possible nh4
    // condensation for each bin, and condense appropriate amounts of nh3 to each bin
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) {
      ASTEM_non_volatiles(mosaic, jaerosolstate(ibin), row(kg, ibin), row(epercent_total, ibin), row(aer_total, ibin),
                          sumkg_h2so4, sumkg_msa, sumkg_nh3, sumkg_hno3, sumkg_hcl,
                          delta_h2so4, delta_tmsa, delta_nh3, delta_hno3, delta_hcl,
                          delta_nh3_max(ibin), delta_hno3_max(ibin), delta_hcl_max(ibin), delta_nh4(ibin));
    });
    member.team_barrier();

    if (delta_h2so4 == 0.0 && delta_tmsa == 0.0) {
      iupdate_phase_state = 0; // mNO
    } else {
      // update gas-phase nh3, in MOSAIC's particle order
      Kokkos::single(Kokkos::PerTeam(member), [&]() {
        for (ordinal_type ibin = 0; ibin < nbin_a; ++ibin) {
          gas(mosaic.inh3_g) = gas(mosaic.inh3_g) - delta_nh4(ibin);
        }
      });
      member.team_barrier();

      iupdate_phase_state = 1; // mYES
    }

    // recompute phase equilibrium (label 100)
    if (iupdate_phase_state == 1) { // mYES
      // conform_electrolytes can change gas, so each particle records what it adds to gas
      // (its rows of gas_bin and hcl_net start at zero; it adds at most once to each gas,
      // so 0 + x is exact), and the changes are applied in MOSAIC's particle order below
      Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) {
        const auto gas_p = row(gas_bin, ibin);
        const auto total_species_p = row(total_species_bin, ibin);
        for (ordinal_type iv = 0; iv < mosaic.ngas_volatile; ++iv) {
          gas_p(iv) = 0.0;
          total_species_p(iv) = 0.0;
        }
        hcl_net(ibin, 0) = 0.0;
        if (static_cast<ordinal_type>(jaerosolstate(ibin)) == mosaic.no_aerosol) return;

        // tot_cl_p records what form_nacl adds to tot_cl_in when it limits gas(ihcl_g) at zero
        real_type tot_cl_p = 0.0;
        conform_electrolytes(mosaic, static_cast<real_type>(mosaic.jtotal), row(aer_total, ibin),
                             row(aer_solid, ibin), row(aer_liquid, ibin), row(aer_total, ibin),
                             gas_p, row(store, ibin), row(electrolyte_total, ibin), total_species_p, tot_cl_p,
                             electrolyte_sum_total(ibin), row(epercent_total, ibin), aer_sum(ibin), row(aer_percent, ibin));
        // what conform_electrolytes adds to gas(ihcl_g), before form_nacl's limit of gas(ihcl_g) at zero
        hcl_net(ibin, 0) = gas_p(mosaic.ihcl_g) - tot_cl_p;

        aerosol_phase_state(mosaic, row(aer_liquid, ibin), row(aer_solid, ibin), row(aer_total, ibin),
                            row(electrolyte_solid, ibin), row(electrolyte_liquid, ibin), row(electrolyte_total, ibin),
                            row(epercent_liquid, ibin), row(epercent_solid, ibin), row(epercent_total, ibin),
                            Keq_sl, Keq_ll, log_gamZ, MDRH_T,
                            jaerosolstate(ibin), jphase(ibin), jhyst_leg(ibin), aH2O_a(ibin), water_a(ibin),
                            mass_dry_a(ibin), vol_dry_a(ibin), mass_wet_a(ibin), vol_wet_a(ibin), growth_factor(ibin),
                            row(jsalt_present, ibin), row(hsalt, ibin), row(phi_salt, ibin), row(phi_salt_old, ibin),
                            row(phi_bar, ibin), row(alpha_salt, ibin), row(sat_ratio, ibin), row(flux_sl, ibin),
                            row(frac_salt_solid, ibin), row(frac_salt_liq, ibin), row(eleliquid, ibin),
                            row(store, ibin), row(na, ibin), row(nc, ibin), row(xeq_a, ibin), row(xeq_c, ibin),
                            row(na_Ma, ibin), row(nc_Mc, ibin), row(aer_percent, ibin), row(molalities, ibin),
                            row(xmol, ibin), row(ma, ibin), row(mc, ibin), row(log_gam, ibin), row(gam, ibin),
                            row(activity, ibin), row(tau_p, ibin), row(tau_d, ibin),
                            electrolyte_sum_solid(ibin), electrolyte_sum_liquid(ibin), aer_sum(ibin),
                            kelvin(ibin), row(kel, ibin), num_a(ibin), sigma_soln(ibin), DpmV(ibin),
                            volume_a(ibin), water_a_up(ibin), sigma_water, T_K, RH_pc);
      });
      member.team_barrier();

      // apply the particles' changes to gas in MOSAIC's particle order
      Kokkos::single(Kokkos::PerTeam(member), [&]() {
        for (ordinal_type ibin = 0; ibin < nbin_a; ++ibin) { // (a particle without aerosol added zeros)
          gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) + gas_bin(ibin, mosaic.ihno3_g);
          gas(mosaic.inh3_g)  = gas(mosaic.inh3_g)  + gas_bin(ibin, mosaic.inh3_g);
          gas(mosaic.ihcl_g)  = gas(mosaic.ihcl_g)  + hcl_net(ibin, 0);
          if (gas(mosaic.ihcl_g) < 0.0) { // as in form_nacl
            total_species(mosaic.ihcl_g) = total_species(mosaic.ihcl_g) - gas(mosaic.ihcl_g);
            tot_cl_in = tot_cl_in - gas(mosaic.ihcl_g);
            gas(mosaic.ihcl_g) = 0.0;
          }
        }
      });
      member.team_barrier();
    }
  } // ASTEM_non_volatiles

  //--------------------------------------------------------------------
  // ASTEM: Adaptive Step Time-Split Euler Method
  //
  // Every thread of the team calls this routine. Per-particle arrays are (nbin_a, n).
  // tot_cl_in is shared. The thread-private scalars at the end of the argument list
  // get the same value on every thread.
  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void ASTEM(const MemberType& member,
             const MosaicModelData<DeviceType>& mosaic,
             const ordinal_type& nbin_a,
             const real_type& dtchem,
             const real_type& T_K,
             const real_type& P_atm,
             const real_type& RH_pc,
             const real_type& sigma_water,
             real_type& aH2O,                                      // thread-private
             const real_type& Kp_nh4no3,
             const real_type& Kp_nh4cl,
             const real_type& Kp_nh4no3_0,
             const real_type& Kp_nh4cl_0,
             const real_type_1d_view_type& Keq_ll,                 // (nrxn_aer_ll)
             const real_type_1d_view_type& Keq_gl,                 // (nrxn_aer_gl)
             const real_type_1d_view_type& Keq_sg,                 // (nrxn_aer_sg)
             const real_type_1d_view_type& Keq_sl,                 // (nrxn_aer_sl)
             const real_type_2d_view_type& log_gamZ,               // (nelectrolyte, nelectrolyte)
             const real_type_1d_view_type& MDRH_T,                 // (63)
             const real_type_1d_view_type& gas,                    // (ngas_volatile)
             const real_type_1d_view_type& total_species,          // (ngas_volatile)
             real_type& tot_cl_in,
             const real_type_1d_view_type& sat_soa,                // (ngas_volatile)
             const real_type_1d_view_type& sum_bin_s,              // (ngas_volatile)
             const real_type_1d_view_type& sum_vdf_s,              // (ngas_volatile)
             const real_type_1d_view_type& sum_vol_s,              // (ngas_volatile)
             const real_type_1d_view_type& avg_df_gas_s,           // (ngas_volatile)
             const real_type_2d_view_type& kg,                     // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& kel,                    // (nbin_a, ngas_volatile)
             const real_type_1d_view_type& delta_nh3_max,          // (nbin_a)
             const real_type_1d_view_type& delta_hno3_max,         // (nbin_a)
             const real_type_1d_view_type& delta_hcl_max,          // (nbin_a)
             const real_type_2d_view_type& aer_solid,              // (nbin_a, naer)
             const real_type_2d_view_type& aer_liquid,             // (nbin_a, naer)
             const real_type_2d_view_type& aer_total,              // (nbin_a, naer)
             const real_type_2d_view_type& electrolyte_solid,      // (nbin_a, nelectrolyte)
             const real_type_2d_view_type& electrolyte_liquid,     // (nbin_a, nelectrolyte)
             const real_type_2d_view_type& electrolyte_total,      // (nbin_a, nelectrolyte)
             const real_type_1d_view_type& electrolyte_sum_solid,  // (nbin_a)
             const real_type_1d_view_type& electrolyte_sum_liquid, // (nbin_a)
             const real_type_1d_view_type& electrolyte_sum_total,  // (nbin_a)
             const real_type_2d_view_type& epercent_solid,         // (nbin_a, nelectrolyte)
             const real_type_2d_view_type& epercent_liquid,        // (nbin_a, nelectrolyte)
             const real_type_2d_view_type& epercent_total,         // (nbin_a, nelectrolyte)
             const real_type_2d_view_type& ma,                     // (nbin_a, nanion)
             const real_type_2d_view_type& mc,                     // (nbin_a, ncation)
             const real_type_2d_view_type& gam,                    // (nbin_a, nelectrolyte)
             const real_type_2d_view_type& activity,               // (nbin_a, nelectrolyte)
             const real_type_1d_view_type& gam_ratio,              // (nbin_a)
             const real_type_1d_view_type& jaerosolstate,          // (nbin_a)
             const real_type_1d_view_type& jphase,                 // (nbin_a)
             const real_type_1d_view_type& jhyst_leg,              // (nbin_a)
             const real_type_1d_view_type& aH2O_a,                 // (nbin_a)
             const real_type_1d_view_type& water_a,                // (nbin_a)
             const real_type_1d_view_type& mass_dry_a,             // (nbin_a)
             const real_type_1d_view_type& vol_dry_a,              // (nbin_a)
             const real_type_1d_view_type& mass_wet_a,             // (nbin_a)
             const real_type_1d_view_type& vol_wet_a,              // (nbin_a)
             const real_type_1d_view_type& dens_dry_a,             // (nbin_a)
             const real_type_1d_view_type& dens_wet_a,             // (nbin_a)
             const real_type_1d_view_type& Dp_dry_a,               // (nbin_a)
             const real_type_1d_view_type& Dp_wet_a,               // (nbin_a)
             const real_type_1d_view_type& area_dry_a,             // (nbin_a)
             const real_type_1d_view_type& area_wet_a,             // (nbin_a)
             const real_type_1d_view_type& growth_factor,          // (nbin_a)
             const real_type_1d_view_type& MDRH,                   // (nbin_a)
             const real_type_1d_view_type& num_a,                  // (nbin_a)
             const real_type_1d_view_type& kelvin,                 // (nbin_a)
             const real_type_1d_view_type& sigma_soln,             // (nbin_a)
             const real_type_1d_view_type& DpmV,                   // (nbin_a)
             const real_type_1d_view_type& volume_a,               // (nbin_a)
             const real_type_1d_view_type& water_a_up,             // (nbin_a)
             const real_type_2d_view_type& df_gas_s,               // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& df_gas_l,               // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& df_gas_o,               // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& phi_volatile_s,         // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& phi_volatile_l,         // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& phi_volatile_o,         // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& flux_s,                 // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& flux_l,                 // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& flux_o,                 // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& Heff,                   // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& integrate_solid,        // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& integrate_liquid,       // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& integrate_total,        // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& volatile_s,             // (nbin_a, ngas_volatile)
             const real_type_2d_view_type& h_s_i_m,                // (nbin_a, ngas_volatile)
             const real_type_1d_view_type& idry_case3a,            // (nbin_a)
             const real_type_2d_view_type& Dg,                     // work (nbin_a, ngas_volatile)
             const real_type_2d_view_type& freepath,               // work (nbin_a, ngas_volatile)
             const real_type_1d_view_type& delta_nh4,              // work (nbin_a)
             const real_type_2d_view_type& sfc_a,                  // work (nbin_a, ngas_volatile)
             const real_type_2d_view_type& store,                  // work (nbin_a, naer)
             const real_type_2d_view_type& aer_percent,            // work (nbin_a, naer)
             const real_type_2d_view_type& na,                     // work (nbin_a, nanion)
             const real_type_2d_view_type& nc,                     // work (nbin_a, ncation)
             const real_type_2d_view_type& xeq_a,                  // work (nbin_a, nanion)
             const real_type_2d_view_type& xeq_c,                  // work (nbin_a, ncation)
             const real_type_2d_view_type& na_Ma,                  // work (nbin_a, nanion)
             const real_type_2d_view_type& nc_Mc,                  // work (nbin_a, ncation)
             const real_type_2d_view_type& molalities,             // work (nbin_a, nelectrolyte)
             const real_type_2d_view_type& xmol,                   // work (nbin_a, nelectrolyte)
             const real_type_2d_view_type& log_gam,                // work (nbin_a, nelectrolyte)
             const real_type_2d_view_type& jsalt_present,          // work (nbin_a, nsalt)
             const real_type_2d_view_type& hsalt,                  // work (nbin_a, nsalt)
             const real_type_2d_view_type& phi_salt,               // work (nbin_a, nsalt)
             const real_type_2d_view_type& phi_salt_old,           // work (nbin_a, nsalt)
             const real_type_2d_view_type& phi_bar,                // work (nbin_a, nsalt)
             const real_type_2d_view_type& alpha_salt,             // work (nbin_a, nsalt)
             const real_type_2d_view_type& sat_ratio,              // work (nbin_a, nsalt)
             const real_type_2d_view_type& flux_sl,                // work (nbin_a, nsalt)
             const real_type_2d_view_type& frac_salt_solid,        // work (nbin_a, nsalt)
             const real_type_2d_view_type& frac_salt_liq,          // work (nbin_a, nsalt)
             const real_type_2d_view_type& eleliquid,              // work (nbin_a, nelectrolyte)
             const real_type_2d_view_type& tau_p,                  // work (nbin_a, nsalt)
             const real_type_2d_view_type& tau_d,                  // work (nbin_a, nsalt)
             const real_type_2d_view_type& gas_bin,                // work (nbin_a, ngas_volatile)
             const real_type_2d_view_type& total_species_bin,      // work (nbin_a, ngas_volatile)
             const real_type_2d_view_type& hcl_net,                // work (nbin_a, 3)
             const real_type_2d_view_type& nh3_net,                // work (nbin_a, 3)
             const real_type_1d_view_type& aer_sum,                // work (nbin_a)
             real_type& jASTEM_call,                               // thread-private
             real_type& cumul_steps_ASTEM,                         // thread-private
             real_type& isteps_ASTEM_max,                          // thread-private
             real_type& jASTEM_fail,                               // thread-private
             real_type& ieqblm_ASTEM,                              // thread-private
             real_type& isteps_ASTEM,                              // thread-private
             real_type& ieqblm_soa,                                // thread-private
             real_type& isteps_SOA) {                              // thread-private

    const auto row = [](const real_type_2d_view_type& v, const ordinal_type ibin) {
      return Kokkos::subview(v, ibin, Kokkos::ALL());
    };

    // update ASTEM call counter
    jASTEM_call = jASTEM_call + 1.0;

    // (MOSAIC also sets iprint_input = mYES here. It only controls MOSAIC's
    // diagnostic prints, which are not ported.)

    // compute aerosol phase state before starting integration
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) {
      if (static_cast<ordinal_type>(jaerosolstate(ibin)) == mosaic.no_aerosol) return;
      aerosol_phase_state(mosaic, row(aer_liquid, ibin), row(aer_solid, ibin), row(aer_total, ibin),
                          row(electrolyte_solid, ibin), row(electrolyte_liquid, ibin), row(electrolyte_total, ibin),
                          row(epercent_liquid, ibin), row(epercent_solid, ibin), row(epercent_total, ibin),
                          Keq_sl, Keq_ll, log_gamZ, MDRH_T,
                          jaerosolstate(ibin), jphase(ibin), jhyst_leg(ibin), aH2O_a(ibin), water_a(ibin),
                          mass_dry_a(ibin), vol_dry_a(ibin), mass_wet_a(ibin), vol_wet_a(ibin), growth_factor(ibin),
                          row(jsalt_present, ibin), row(hsalt, ibin), row(phi_salt, ibin), row(phi_salt_old, ibin),
                          row(phi_bar, ibin), row(alpha_salt, ibin), row(sat_ratio, ibin), row(flux_sl, ibin),
                          row(frac_salt_solid, ibin), row(frac_salt_liq, ibin), row(eleliquid, ibin),
                          row(store, ibin), row(na, ibin), row(nc, ibin), row(xeq_a, ibin), row(xeq_c, ibin),
                          row(na_Ma, ibin), row(nc_Mc, ibin), row(aer_percent, ibin), row(molalities, ibin),
                          row(xmol, ibin), row(ma, ibin), row(mc, ibin), row(log_gam, ibin), row(gam, ibin),
                          row(activity, ibin), row(tau_p, ibin), row(tau_d, ibin),
                          electrolyte_sum_solid(ibin), electrolyte_sum_liquid(ibin), aer_sum(ibin),
                          kelvin(ibin), row(kel, ibin), num_a(ibin), sigma_soln(ibin), DpmV(ibin),
                          volume_a(ibin), water_a_up(ibin), sigma_water, T_K, RH_pc);
      calc_dry_n_wet_aerosol_props(mosaic, row(aer_total, ibin), water_a(ibin), num_a(ibin), jaerosolstate(ibin),
                                   mass_dry_a(ibin), vol_dry_a(ibin), mass_wet_a(ibin), vol_wet_a(ibin),
                                   dens_dry_a(ibin), dens_wet_a(ibin), Dp_dry_a(ibin), Dp_wet_a(ibin),
                                   area_dry_a(ibin), area_wet_a(ibin));
    });
    member.team_barrier();

    // MOSAIC's aerosol_phase_state sets aH2O = RH_pc*0.01 for each particle it is called for.
    // Before that, update_thermodynamic_constants' molality_0 can have limited aH2O (below
    // 10 % RH), so from here on aH2O is RH_pc*0.01 again if any particle has aerosol.
    // aH2O is thread-private: every thread makes the same check. (aerosol_phase_state never
    // sets no_aerosol, so checking after the loop is the same as checking before each call.)
    for (ordinal_type ibin = 0; ibin < nbin_a; ++ibin) {
      if (static_cast<ordinal_type>(jaerosolstate(ibin)) != mosaic.no_aerosol) {
        aH2O = RH_pc*0.01;
        break;
      }
    }

    // compute new gas-aerosol mass transfer coefficients
    // (the loop over bins of MOSAIC's aerosolmtc, which skips bins with no aerosol)
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) {
      if (static_cast<ordinal_type>(jaerosolstate(ibin)) == mosaic.no_aerosol) return; // goto 11
      aerosolmtc(mosaic, T_K, P_atm, jaerosolstate(ibin), row(aer_total, ibin), water_a(ibin), num_a(ibin),
                 row(kg, ibin), row(Dg, ibin), row(freepath, ibin),
                 mass_dry_a(ibin), vol_dry_a(ibin), mass_wet_a(ibin), vol_wet_a(ibin),
                 dens_dry_a(ibin), dens_wet_a(ibin), Dp_dry_a(ibin), Dp_wet_a(ibin),
                 area_dry_a(ibin), area_wet_a(ibin));
    });
    member.team_barrier();

    // condense h2so4, msa, and nh3 only
    ASTEM_non_volatiles(member, mosaic, nbin_a, dtchem, sigma_water, T_K, RH_pc, Keq_ll, Keq_sl, log_gamZ, MDRH_T,
                        gas, total_species, tot_cl_in, kg, kel, delta_nh3_max, delta_hno3_max, delta_hcl_max,
                        aer_solid, aer_liquid, aer_total, electrolyte_solid, electrolyte_liquid, electrolyte_total,
                        electrolyte_sum_solid, electrolyte_sum_liquid, electrolyte_sum_total,
                        epercent_solid, epercent_liquid, epercent_total, ma, mc, gam, activity,
                        jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a,
                        mass_dry_a, vol_dry_a, mass_wet_a, vol_wet_a, growth_factor,
                        num_a, kelvin, sigma_soln, DpmV, volume_a, water_a_up,
                        delta_nh4, store, aer_percent, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc, molalities, xmol, log_gam,
                        jsalt_present, hsalt, phi_salt, phi_salt_old, phi_bar, alpha_salt, sat_ratio, flux_sl,
                        frac_salt_solid, frac_salt_liq, eleliquid, tau_p, tau_d, gas_bin, total_species_bin, hcl_net,
                        aer_sum); // analytical solution

    // condense inorganic semi-volatile gases hno3, hcl, nh3, and co2
    ASTEM_semi_volatiles(member, mosaic, nbin_a, dtchem, aH2O, Kp_nh4no3, Kp_nh4cl, Kp_nh4no3_0, Kp_nh4cl_0,
                         Keq_ll, Keq_gl, Keq_sg, Keq_sl, log_gamZ, MDRH_T, gas, total_species, tot_cl_in,
                         sum_bin_s, sum_vdf_s, sum_vol_s, avg_df_gas_s, kg, kel,
                         delta_nh3_max, delta_hno3_max, delta_hcl_max, aer_solid, aer_liquid, aer_total,
                         electrolyte_solid, electrolyte_liquid, electrolyte_total,
                         electrolyte_sum_solid, electrolyte_sum_liquid, electrolyte_sum_total,
                         epercent_solid, epercent_liquid, epercent_total, ma, mc, gam, activity, gam_ratio,
                         jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a, mass_dry_a, vol_dry_a, mass_wet_a,
                         vol_wet_a, growth_factor, MDRH, df_gas_s, df_gas_l, phi_volatile_s, phi_volatile_l,
                         flux_s, flux_l, Heff, integrate_solid, integrate_liquid, volatile_s, h_s_i_m, idry_case3a,
                         sfc_a, store, aer_percent, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc, molalities, xmol, log_gam,
                         jsalt_present, hsalt, phi_salt, phi_salt_old, phi_bar, alpha_salt, sat_ratio, flux_sl,
                         frac_salt_solid, frac_salt_liq, eleliquid, tau_p, tau_d, gas_bin, total_species_bin,
                         hcl_net, nh3_net, aer_sum, cumul_steps_ASTEM, isteps_ASTEM_max, jASTEM_fail, ieqblm_ASTEM,
                         isteps_ASTEM); // semi-implicit + explicit euler

    // condense secondary organic gases (8 sorgam species)
    ASTEM_secondary_organics(member, mosaic, nbin_a, dtchem, gas, total_species, sat_soa, aer_total, kg,
                             jaerosolstate, df_gas_o, flux_o, phi_volatile_o, phi_volatile_l, Heff,
                             integrate_total, sfc_a, ieqblm_soa, isteps_SOA); // semi-implicit euler
  } // ASTEM

  //--------------------------------------------------------------------
  // MOSAIC_dynamic_solver: interface to the dynamic gas-particle exchange solver
  //
  // Every thread of the team calls this routine. Per-particle arrays are (nbin_a, n).
  // tot_cl_in is shared. The thread-private scalars at the end of the argument list
  // get the same value on every thread.
  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void MOSAIC_dynamic_solver(const MemberType& member,
                             const MosaicModelData<DeviceType>& mosaic,
                             const ordinal_type& nbin_a,
                             const real_type& dtchem,
                             const real_type& mGAS_AER_XFER,                       // mON (1.0) or mOFF (0.0)
                             const real_type& T_K,
                             const real_type& P_atm,
                             const real_type& RH_pc,
                             const real_type& sigma_water,
                             real_type& aH2O,                                      // thread-private
                             const real_type& Kp_nh4no3,
                             const real_type& Kp_nh4cl,
                             const real_type& Kp_nh4no3_0,
                             const real_type& Kp_nh4cl_0,
                             const real_type_1d_view_type& Keq_ll,                 // (nrxn_aer_ll)
                             const real_type_1d_view_type& Keq_gl,                 // (nrxn_aer_gl)
                             const real_type_1d_view_type& Keq_sg,                 // (nrxn_aer_sg)
                             const real_type_1d_view_type& Keq_sl,                 // (nrxn_aer_sl)
                             const real_type_2d_view_type& log_gamZ,               // (nelectrolyte, nelectrolyte)
                             const real_type_1d_view_type& MDRH_T,                 // (63)
                             const real_type_1d_view_type& gas,                    // (ngas_volatile)
                             const real_type_1d_view_type& total_species,          // (ngas_volatile)
                             real_type& tot_cl_in,
                             const real_type_1d_view_type& sat_soa,                // (ngas_volatile)
                             const real_type_1d_view_type& sum_bin_s,              // (ngas_volatile)
                             const real_type_1d_view_type& sum_vdf_s,              // (ngas_volatile)
                             const real_type_1d_view_type& sum_vol_s,              // (ngas_volatile)
                             const real_type_1d_view_type& avg_df_gas_s,           // (ngas_volatile)
                             const real_type_2d_view_type& kg,                     // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& kel,                    // (nbin_a, ngas_volatile)
                             const real_type_1d_view_type& delta_nh3_max,          // (nbin_a)
                             const real_type_1d_view_type& delta_hno3_max,         // (nbin_a)
                             const real_type_1d_view_type& delta_hcl_max,          // (nbin_a)
                             const real_type_2d_view_type& aer_solid,              // (nbin_a, naer)
                             const real_type_2d_view_type& aer_liquid,             // (nbin_a, naer)
                             const real_type_2d_view_type& aer_total,              // (nbin_a, naer)
                             const real_type_2d_view_type& electrolyte_solid,      // (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& electrolyte_liquid,     // (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& electrolyte_total,      // (nbin_a, nelectrolyte)
                             const real_type_1d_view_type& electrolyte_sum_solid,  // (nbin_a)
                             const real_type_1d_view_type& electrolyte_sum_liquid, // (nbin_a)
                             const real_type_1d_view_type& electrolyte_sum_total,  // (nbin_a)
                             const real_type_2d_view_type& epercent_solid,         // (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& epercent_liquid,        // (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& epercent_total,         // (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& ma,                     // (nbin_a, nanion)
                             const real_type_2d_view_type& mc,                     // (nbin_a, ncation)
                             const real_type_2d_view_type& gam,                    // (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& activity,               // (nbin_a, nelectrolyte)
                             const real_type_1d_view_type& gam_ratio,              // (nbin_a)
                             const real_type_1d_view_type& jaerosolstate,          // (nbin_a)
                             const real_type_1d_view_type& jphase,                 // (nbin_a)
                             const real_type_1d_view_type& jhyst_leg,              // (nbin_a)
                             const real_type_1d_view_type& aH2O_a,                 // (nbin_a)
                             const real_type_1d_view_type& water_a,                // (nbin_a)
                             const real_type_1d_view_type& mass_dry_a,             // (nbin_a)
                             const real_type_1d_view_type& vol_dry_a,              // (nbin_a)
                             const real_type_1d_view_type& mass_wet_a,             // (nbin_a)
                             const real_type_1d_view_type& vol_wet_a,              // (nbin_a)
                             const real_type_1d_view_type& dens_dry_a,             // (nbin_a)
                             const real_type_1d_view_type& dens_wet_a,             // (nbin_a)
                             const real_type_1d_view_type& Dp_dry_a,               // (nbin_a)
                             const real_type_1d_view_type& Dp_wet_a,               // (nbin_a)
                             const real_type_1d_view_type& area_dry_a,             // (nbin_a)
                             const real_type_1d_view_type& area_wet_a,             // (nbin_a)
                             const real_type_1d_view_type& growth_factor,          // (nbin_a)
                             const real_type_1d_view_type& MDRH,                   // (nbin_a)
                             const real_type_1d_view_type& num_a,                  // (nbin_a)
                             const real_type_1d_view_type& kelvin,                 // (nbin_a)
                             const real_type_1d_view_type& sigma_soln,             // (nbin_a)
                             const real_type_1d_view_type& DpmV,                   // (nbin_a)
                             const real_type_1d_view_type& volume_a,               // (nbin_a)
                             const real_type_1d_view_type& water_a_up,             // (nbin_a)
                             const real_type_1d_view_type& water_a_hyst,           // (nbin_a)
                             const real_type_2d_view_type& df_gas_s,               // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& df_gas_l,               // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& df_gas_o,               // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& phi_volatile_s,         // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& phi_volatile_l,         // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& phi_volatile_o,         // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& flux_s,                 // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& flux_l,                 // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& flux_o,                 // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& Heff,                   // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& integrate_solid,        // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& integrate_liquid,       // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& integrate_total,        // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& volatile_s,             // (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& h_s_i_m,                // (nbin_a, ngas_volatile)
                             const real_type_1d_view_type& idry_case3a,            // (nbin_a)
                             const real_type_2d_view_type& Dg,                     // work (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& freepath,               // work (nbin_a, ngas_volatile)
                             const real_type_1d_view_type& delta_nh4,              // work (nbin_a)
                             const real_type_2d_view_type& sfc_a,                  // work (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& store,                  // work (nbin_a, naer)
                             const real_type_2d_view_type& aer_percent,            // work (nbin_a, naer)
                             const real_type_2d_view_type& na,                     // work (nbin_a, nanion)
                             const real_type_2d_view_type& nc,                     // work (nbin_a, ncation)
                             const real_type_2d_view_type& xeq_a,                  // work (nbin_a, nanion)
                             const real_type_2d_view_type& xeq_c,                  // work (nbin_a, ncation)
                             const real_type_2d_view_type& na_Ma,                  // work (nbin_a, nanion)
                             const real_type_2d_view_type& nc_Mc,                  // work (nbin_a, ncation)
                             const real_type_2d_view_type& molalities,             // work (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& xmol,                   // work (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& log_gam,                // work (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& jsalt_present,          // work (nbin_a, nsalt)
                             const real_type_2d_view_type& hsalt,                  // work (nbin_a, nsalt)
                             const real_type_2d_view_type& phi_salt,               // work (nbin_a, nsalt)
                             const real_type_2d_view_type& phi_salt_old,           // work (nbin_a, nsalt)
                             const real_type_2d_view_type& phi_bar,                // work (nbin_a, nsalt)
                             const real_type_2d_view_type& alpha_salt,             // work (nbin_a, nsalt)
                             const real_type_2d_view_type& sat_ratio,              // work (nbin_a, nsalt)
                             const real_type_2d_view_type& flux_sl,                // work (nbin_a, nsalt)
                             const real_type_2d_view_type& frac_salt_solid,        // work (nbin_a, nsalt)
                             const real_type_2d_view_type& frac_salt_liq,          // work (nbin_a, nsalt)
                             const real_type_2d_view_type& eleliquid,              // work (nbin_a, nelectrolyte)
                             const real_type_2d_view_type& tau_p,                  // work (nbin_a, nsalt)
                             const real_type_2d_view_type& tau_d,                  // work (nbin_a, nsalt)
                             const real_type_2d_view_type& gas_bin,                // work (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& total_species_bin,      // work (nbin_a, ngas_volatile)
                             const real_type_2d_view_type& hcl_net,                // work (nbin_a, 3)
                             const real_type_2d_view_type& nh3_net,                // work (nbin_a, 3)
                             const real_type_1d_view_type& aer_sum,                // work (nbin_a)
                             real_type& jASTEM_call,                               // thread-private
                             real_type& cumul_steps_ASTEM,                         // thread-private
                             real_type& isteps_ASTEM_max,                          // thread-private
                             real_type& jASTEM_fail,                               // thread-private
                             real_type& ieqblm_ASTEM,                              // thread-private
                             real_type& isteps_ASTEM,                              // thread-private
                             real_type& ieqblm_soa,                                // thread-private
                             real_type& isteps_SOA) {                              // thread-private

    const auto row = [](const real_type_2d_view_type& v, const ordinal_type ibin) {
      return Kokkos::subview(v, ibin, Kokkos::ALL());
    };

    // conform_electrolytes can change gas, so each particle records what it adds to gas
    // (its rows of gas_bin and hcl_net start at zero), and the changes are applied in
    // MOSAIC's particle order below
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) { // do 500
      const auto gas_p = row(gas_bin, ibin);
      const auto total_species_p = row(total_species_bin, ibin);
      for (ordinal_type iv = 0; iv < mosaic.ngas_volatile; ++iv) {
        gas_p(iv) = 0.0;
        total_species_p(iv) = 0.0;
      }
      hcl_net(ibin, 0) = 0.0;

      check_aerosol_mass(mosaic, row(aer_total, ibin), mass_dry_a(ibin), jphase(ibin), jaerosolstate(ibin), num_a(ibin));
      if (static_cast<ordinal_type>(jaerosolstate(ibin)) == mosaic.no_aerosol) return; // goto 500

      // tot_cl_p records what form_nacl adds to tot_cl_in when it limits gas(ihcl_g) at zero
      real_type tot_cl_p = 0.0;
      conform_electrolytes(mosaic, static_cast<real_type>(mosaic.jtotal), row(aer_total, ibin),
                           row(aer_solid, ibin), row(aer_liquid, ibin), row(aer_total, ibin),
                           gas_p, row(store, ibin), row(electrolyte_total, ibin), total_species_p, tot_cl_p,
                           electrolyte_sum_total(ibin), row(epercent_total, ibin), aer_sum(ibin),
                           row(aer_percent, ibin)); // conforms aer(jtotal) to a valid aerosol
      // what conform_electrolytes adds to gas(ihcl_g), before form_nacl's limit of gas(ihcl_g) at zero
      hcl_net(ibin, 0) = gas_p(mosaic.ihcl_g) - tot_cl_p;

      check_aerosol_mass(mosaic, row(aer_total, ibin), mass_dry_a(ibin), jphase(ibin), jaerosolstate(ibin),
                         num_a(ibin)); // check mass again after conform_electrolytes
    }); // 500
    member.team_barrier();

    // apply the particles' changes to gas in MOSAIC's particle order
    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      for (ordinal_type ibin = 0; ibin < nbin_a; ++ibin) {
        gas(mosaic.ihno3_g) = gas(mosaic.ihno3_g) + gas_bin(ibin, mosaic.ihno3_g);
        gas(mosaic.inh3_g)  = gas(mosaic.inh3_g)  + gas_bin(ibin, mosaic.inh3_g);
        gas(mosaic.ihcl_g)  = gas(mosaic.ihcl_g)  + hcl_net(ibin, 0);
        if (gas(mosaic.ihcl_g) < 0.0) { // as in form_nacl
          total_species(mosaic.ihcl_g) = total_species(mosaic.ihcl_g) - gas(mosaic.ihcl_g);
          tot_cl_in = tot_cl_in - gas(mosaic.ihcl_g);
          gas(mosaic.ihcl_g) = 0.0;
        }
      }
    });
    member.team_barrier();

    // do dynamic gas-aerosol mass transfer for dtchem [s]
    if (mGAS_AER_XFER == 1.0) { // mON
      ASTEM(member, mosaic, nbin_a, dtchem, T_K, P_atm, RH_pc, sigma_water, aH2O, Kp_nh4no3, Kp_nh4cl,
            Kp_nh4no3_0, Kp_nh4cl_0, Keq_ll, Keq_gl, Keq_sg, Keq_sl, log_gamZ, MDRH_T, gas, total_species,
            tot_cl_in, sat_soa, sum_bin_s, sum_vdf_s, sum_vol_s, avg_df_gas_s, kg, kel, delta_nh3_max,
            delta_hno3_max, delta_hcl_max, aer_solid, aer_liquid, aer_total, electrolyte_solid,
            electrolyte_liquid, electrolyte_total, electrolyte_sum_solid, electrolyte_sum_liquid,
            electrolyte_sum_total, epercent_solid, epercent_liquid, epercent_total, ma, mc, gam, activity,
            gam_ratio, jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a, mass_dry_a, vol_dry_a, mass_wet_a,
            vol_wet_a, dens_dry_a, dens_wet_a, Dp_dry_a, Dp_wet_a, area_dry_a, area_wet_a, growth_factor, MDRH,
            num_a, kelvin, sigma_soln, DpmV, volume_a, water_a_up, df_gas_s, df_gas_l, df_gas_o, phi_volatile_s,
            phi_volatile_l, phi_volatile_o, flux_s, flux_l, flux_o, Heff, integrate_solid, integrate_liquid,
            integrate_total, volatile_s, h_s_i_m, idry_case3a, Dg, freepath, delta_nh4, sfc_a, store,
            aer_percent, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc, molalities, xmol, log_gam, jsalt_present, hsalt,
            phi_salt, phi_salt_old, phi_bar, alpha_salt, sat_ratio, flux_sl, frac_salt_solid, frac_salt_liq,
            eleliquid, tau_p, tau_d, gas_bin, total_species_bin, hcl_net, nh3_net, aer_sum, jASTEM_call,
            cumul_steps_ASTEM, isteps_ASTEM_max, jASTEM_fail, ieqblm_ASTEM, isteps_ASTEM, ieqblm_soa, isteps_SOA);
    }

    // final water, mass and density of each particle
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) { // do 600
      if (static_cast<ordinal_type>(jaerosolstate(ibin)) == mosaic.no_aerosol) return; // goto 600

      if (static_cast<ordinal_type>(jhyst_leg(ibin)) == mosaic.jhyst_lo) {
        water_a_hyst(ibin) = 0.0;
      } else if (static_cast<ordinal_type>(jhyst_leg(ibin)) == mosaic.jhyst_up) {
        aerosol_water_up(mosaic, row(electrolyte_total, ibin), water_a_up(ibin)); // at 60% RH
        water_a_hyst(ibin) = water_a_up(ibin);
      }

      calc_dry_n_wet_aerosol_props(mosaic, row(aer_total, ibin), water_a(ibin), num_a(ibin), jaerosolstate(ibin),
                                   mass_dry_a(ibin), vol_dry_a(ibin), mass_wet_a(ibin), vol_wet_a(ibin),
                                   dens_dry_a(ibin), dens_wet_a(ibin), Dp_dry_a(ibin), Dp_wet_a(ibin),
                                   area_dry_a(ibin), area_wet_a(ibin)); // compute final mass and density
    }); // 600
    member.team_barrier();
  } // MOSAIC_dynamic_solver

  //--------------------------------------------------------------------
  // initialize_mosaic_variables: initializes all the MOSAIC variables to zero or their default values
  //
  // Every thread of the team calls this routine. Per-particle arrays are (nbin_a, n).
  // (MOSAIC also zeroes mass_soluble_a, which nothing reads, and df_gas, which only
  // MOSAIC's LSODE solver uses. Neither is ported.)
  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void initialize_mosaic_variables(const MemberType& member,
                                   const MosaicModelData<DeviceType>& mosaic,
                                   const ordinal_type& nbin_a,
                                   const real_type_1d_view_type& gas,                // (ngas_volatile)
                                   const real_type_1d_view_type& mass_dry_a,         // (nbin_a)
                                   const real_type_2d_view_type& electrolyte_solid,  // (nbin_a, nelectrolyte)
                                   const real_type_2d_view_type& electrolyte_liquid, // (nbin_a, nelectrolyte)
                                   const real_type_2d_view_type& electrolyte_total,  // (nbin_a, nelectrolyte)
                                   const real_type_2d_view_type& activity,           // (nbin_a, nelectrolyte)
                                   const real_type_2d_view_type& gam,                // (nbin_a, nelectrolyte)
                                   const real_type_1d_view_type& gam_ratio,          // (nbin_a)
                                   const real_type_2d_view_type& flux_s,             // (nbin_a, ngas_volatile)
                                   const real_type_2d_view_type& flux_l,             // (nbin_a, ngas_volatile)
                                   const real_type_2d_view_type& kg,                 // (nbin_a, ngas_volatile)
                                   const real_type_2d_view_type& phi_volatile_s,     // (nbin_a, ngas_volatile)
                                   const real_type_2d_view_type& phi_volatile_l,     // (nbin_a, ngas_volatile)
                                   const real_type_2d_view_type& volatile_s,         // (nbin_a, ngas_volatile)
                                   const real_type_1d_view_type& jaerosolstate,      // (nbin_a)
                                   const real_type_1d_view_type& jphase,             // (nbin_a)
                                   const real_type_2d_view_type& mc,                 // (nbin_a, ncation)
                                   const real_type_2d_view_type& ma) {               // (nbin_a, nanion)

    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      for (ordinal_type iv = 0; iv < mosaic.ngas_ioa; ++iv) {
        gas(iv) = 0.0;
      }
    });

    // initialize to zero
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) {
      mass_dry_a(ibin) = 0.0;

      for (ordinal_type je = 0; je < mosaic.nelectrolyte; ++je) {
        electrolyte_total(ibin, je)  = 0.0;
        electrolyte_solid(ibin, je)  = 0.0;
        electrolyte_liquid(ibin, je) = 0.0;
        activity(ibin, je)           = 0.0;
        gam(ibin, je)                = 0.0;
      }

      gam_ratio(ibin) = 0.0;

      for (ordinal_type iv = 0; iv < mosaic.ngas_ioa; ++iv) {
        flux_s(ibin, iv)         = 0.0;
        flux_l(ibin, iv)         = 0.0;
        kg(ibin, iv)             = 0.0;
        phi_volatile_s(ibin, iv) = 0.0;
        phi_volatile_l(ibin, iv) = 0.0;
        volatile_s(ibin, iv)     = 0.0;
      }

      jaerosolstate(ibin) = -1.0; // initialize to default value
      jphase(ibin) = 0.0;

      for (ordinal_type jc = 0; jc < mosaic.ncation; ++jc) {
        mc(ibin, jc) = 0.0;
      }

      for (ordinal_type ja = 0; ja < mosaic.nanion; ++ja) {
        ma(ibin, ja) = 0.0;
      }
    }); // ibin
    member.team_barrier();
  } // initialize_mosaic_variables

  //--------------------------------------------------------------------
  // map_mosaic_species_BOX: maps cnn (molec/cc) to and from MOSAIC's gas (nmol/m^3)
  //
  // imap = 0.0 maps cnn into gas, imap = 1.0 maps gas back into cnn. (MOSAIC's
  // aerosol mapping here is commented out, so its cnva1 and cnva2 are not ported.)
  KOKKOS_INLINE_FUNCTION static
  void map_mosaic_species_BOX(const MosaicModelData<DeviceType>& mosaic,
                              const real_type& imap,
                              const real_type& cair_mol_m3,
                              const real_type_1d_view_type& cnn,  // (ngas_max)
                              const real_type_1d_view_type& gas,  // (ngas_volatile)
                              real_type& conv1a,
                              real_type& conv1b,
                              real_type& conv2a,
                              real_type& conv2b) {

    // define conversion factors
    conv1a = cair_mol_m3*1.e9;      // converts q/mol(air) to nq/m^3 (q = mol or g)
    conv1b = 1./conv1a;             // converts nq/m^3 to q/mol(air)
    conv2a = cair_mol_m3*18.*1.e-3; // converts mol(h2o)/mol(air) to kg(h2o)/m^3(air)
    conv2b = 1./conv2a;             // converts kg(h2o)/m^3(air) to mol(h2o)/mol(air)

    // BOX
    const real_type conv1 = 1.e15/mosaic.avogad; // converts (molec/cc) to (nmol/m^3)
    const real_type conv2 = 1./conv1;            // converts (nmol/m^3) to (molec/cc)

    if (imap == 0.0) { // map cnn (molec/cc) into stot (nmol/m^3)
      // gas
      gas(mosaic.ih2so4_g) = cnn(mosaic.kh2so4)*conv1; // nmol/m^3
      gas(mosaic.ihno3_g)  = cnn(mosaic.khno3)*conv1;
      gas(mosaic.ihcl_g)   = cnn(mosaic.khcl)*conv1;
      gas(mosaic.inh3_g)   = cnn(mosaic.knh3)*conv1;
      gas(mosaic.imsa_g)   = cnn(mosaic.kmsa)*conv1;
      gas(mosaic.iaro1_g)  = cnn(mosaic.karo1)*conv1;
      gas(mosaic.iaro2_g)  = cnn(mosaic.karo2)*conv1;
      gas(mosaic.ialk1_g)  = cnn(mosaic.kalk1)*conv1;
      gas(mosaic.iole1_g)  = cnn(mosaic.kole1)*conv1;
      gas(mosaic.iapi1_g)  = cnn(mosaic.kapi1)*conv1;
      gas(mosaic.iapi2_g)  = cnn(mosaic.kapi2)*conv1;
      gas(mosaic.ilim1_g)  = cnn(mosaic.klim1)*conv1;
      gas(mosaic.ilim2_g)  = cnn(mosaic.klim2)*conv1;
    } else {           // map stot (nmol/m^3) back into cnn (umol/m^3)
      // gas
      cnn(mosaic.kh2so4) = gas(mosaic.ih2so4_g)*conv2;
      cnn(mosaic.khno3)  = gas(mosaic.ihno3_g)*conv2;
      cnn(mosaic.khcl)   = gas(mosaic.ihcl_g)*conv2;
      cnn(mosaic.knh3)   = gas(mosaic.inh3_g)*conv2;
      cnn(mosaic.kmsa)   = gas(mosaic.imsa_g)*conv2;
      cnn(mosaic.karo1)  = gas(mosaic.iaro1_g)*conv2;
      cnn(mosaic.karo2)  = gas(mosaic.iaro2_g)*conv2;
      cnn(mosaic.kalk1)  = gas(mosaic.ialk1_g)*conv2;
      cnn(mosaic.kole1)  = gas(mosaic.iole1_g)*conv2;
      cnn(mosaic.kapi1)  = gas(mosaic.iapi1_g)*conv2;
      cnn(mosaic.kapi2)  = gas(mosaic.iapi2_g)*conv2;
      cnn(mosaic.klim1)  = gas(mosaic.ilim1_g)*conv2;
      cnn(mosaic.klim2)  = gas(mosaic.ilim2_g)*conv2;
    }
  } // map_mosaic_species_BOX

  //--------------------------------------------------------------------
  // overall_massbal_in: total mass of each inorganic species (gas + particles) before the time step
  KOKKOS_INLINE_FUNCTION static
  void overall_massbal_in(const MosaicModelData<DeviceType>& mosaic,
                          const ordinal_type& nbin_a,
                          const real_type_1d_view_type& gas,           // (ngas_volatile)
                          const real_type_2d_view_type& aer_total,     // (nbin_a, naer)
                          real_type& tot_so4_in,
                          real_type& tot_no3_in,
                          real_type& tot_cl_in,
                          real_type& tot_nh4_in,
                          real_type& tot_na_in,
                          real_type& tot_ca_in,
                          const real_type_1d_view_type& total_species) { // (ngas_volatile)

    tot_so4_in = gas(mosaic.ih2so4_g);
    tot_no3_in = gas(mosaic.ihno3_g);
    tot_cl_in  = gas(mosaic.ihcl_g);
    tot_nh4_in = gas(mosaic.inh3_g);
    tot_na_in  = 0.0;
    tot_ca_in  = 0.0;

    for (ordinal_type ibin = 0; ibin < nbin_a; ++ibin) {
      tot_so4_in = tot_so4_in + aer_total(ibin, mosaic.iso4_a);
      tot_no3_in = tot_no3_in + aer_total(ibin, mosaic.ino3_a);
      tot_cl_in  = tot_cl_in  + aer_total(ibin, mosaic.icl_a);
      tot_nh4_in = tot_nh4_in + aer_total(ibin, mosaic.inh4_a);
      tot_na_in  = tot_na_in  + aer_total(ibin, mosaic.ina_a);
      tot_ca_in  = tot_ca_in  + aer_total(ibin, mosaic.ica_a);
    }

    total_species(mosaic.inh3_g)  = tot_nh4_in;
    total_species(mosaic.ihno3_g) = tot_no3_in;
    total_species(mosaic.ihcl_g)  = tot_cl_in;
  } // overall_massbal_in

  //--------------------------------------------------------------------
  // MOSAIC_BOX: MOSAIC (Model for Simulating Aerosol Interactions and Chemistry) for one time step
  //
  // Every thread of the team calls this routine. Per-particle arrays are (nbin_a, n).
  // cnn, gas, total_species and the tot_*_in are shared. The thread-private scalars
  // get the same value on every thread. RH, te, pr_atm, cair_molm3 and cnn are MOSAIC's
  // module_data_mosaic_main values, which PartMC's mosaic_from_partmc sets.
  template<typename MemberType>
  KOKKOS_INLINE_FUNCTION static
  void MOSAIC_BOX(const MemberType& member,
                  const MosaicModelData<DeviceType>& mosaic,
                  const ordinal_type& nbin_a,
                  const real_type& dtchem,
                  const real_type& RH,                                  // RH(%)
                  const real_type& te,                                  // T(K)
                  const real_type& pr_atm,                              // P(atm)
                  const real_type& cair_molm3,                          // air conc in mol/m3
                  const real_type_1d_view_type& cnn,                    // (ngas_max) gas species [molec/cc]
                  const real_type& mGAS_AER_XFER,                       // mON (1.0) or mOFF (0.0)
                  real_type& RH_pc,                                     // thread-private
                  real_type& aH2O,                                      // thread-private
                  real_type& P_atm,                                     // thread-private
                  real_type& T_K,                                       // thread-private
                  real_type& cair_mol_m3,                               // thread-private
                  real_type& cair_mol_cc,                               // thread-private
                  real_type& conv1a,                                    // thread-private
                  real_type& conv1b,                                    // thread-private
                  real_type& conv2a,                                    // thread-private
                  real_type& conv2b,                                    // thread-private
                  real_type& sigma_water,                               // thread-private
                  real_type& Kp_nh3,                                    // thread-private
                  real_type& Kp_nh4no3,                                 // thread-private
                  real_type& Kp_nh4cl,                                  // thread-private
                  real_type& Kp_nh4no3_0,                               // thread-private
                  real_type& Kp_nh4cl_0,                                // thread-private
                  const real_type_1d_view_type& Keq_ll,                 // (nrxn_aer_ll)
                  const real_type_1d_view_type& Keq_gl,                 // (nrxn_aer_gl)
                  const real_type_1d_view_type& Keq_sg,                 // (nrxn_aer_sg)
                  const real_type_1d_view_type& Keq_sl,                 // (nrxn_aer_sl)
                  const real_type_2d_view_type& log_gamZ,               // (nelectrolyte, nelectrolyte)
                  const real_type_1d_view_type& MDRH_T,                 // (63)
                  const real_type_1d_view_type& Po_soa,                 // (ngas_volatile)
                  const real_type_1d_view_type& sat_soa,                // (ngas_volatile)
                  const real_type_1d_view_type& gas,                    // (ngas_volatile)
                  const real_type_1d_view_type& total_species,          // (ngas_volatile)
                  real_type& tot_so4_in,
                  real_type& tot_no3_in,
                  real_type& tot_cl_in,
                  real_type& tot_nh4_in,
                  real_type& tot_na_in,
                  real_type& tot_ca_in,
                  const real_type_1d_view_type& sum_bin_s,              // (ngas_volatile)
                  const real_type_1d_view_type& sum_vdf_s,              // (ngas_volatile)
                  const real_type_1d_view_type& sum_vol_s,              // (ngas_volatile)
                  const real_type_1d_view_type& avg_df_gas_s,           // (ngas_volatile)
                  const real_type_2d_view_type& kg,                     // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& kel,                    // (nbin_a, ngas_volatile)
                  const real_type_1d_view_type& delta_nh3_max,          // (nbin_a)
                  const real_type_1d_view_type& delta_hno3_max,         // (nbin_a)
                  const real_type_1d_view_type& delta_hcl_max,          // (nbin_a)
                  const real_type_2d_view_type& aer_solid,              // (nbin_a, naer)
                  const real_type_2d_view_type& aer_liquid,             // (nbin_a, naer)
                  const real_type_2d_view_type& aer_total,              // (nbin_a, naer)
                  const real_type_2d_view_type& electrolyte_solid,      // (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& electrolyte_liquid,     // (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& electrolyte_total,      // (nbin_a, nelectrolyte)
                  const real_type_1d_view_type& electrolyte_sum_solid,  // (nbin_a)
                  const real_type_1d_view_type& electrolyte_sum_liquid, // (nbin_a)
                  const real_type_1d_view_type& electrolyte_sum_total,  // (nbin_a)
                  const real_type_2d_view_type& epercent_solid,         // (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& epercent_liquid,        // (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& epercent_total,         // (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& ma,                     // (nbin_a, nanion)
                  const real_type_2d_view_type& mc,                     // (nbin_a, ncation)
                  const real_type_2d_view_type& gam,                    // (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& activity,               // (nbin_a, nelectrolyte)
                  const real_type_1d_view_type& gam_ratio,              // (nbin_a)
                  const real_type_1d_view_type& jaerosolstate,          // (nbin_a)
                  const real_type_1d_view_type& jphase,                 // (nbin_a)
                  const real_type_1d_view_type& jhyst_leg,              // (nbin_a)
                  const real_type_1d_view_type& aH2O_a,                 // (nbin_a)
                  const real_type_1d_view_type& water_a,                // (nbin_a)
                  const real_type_1d_view_type& mass_dry_a,             // (nbin_a)
                  const real_type_1d_view_type& vol_dry_a,              // (nbin_a)
                  const real_type_1d_view_type& mass_wet_a,             // (nbin_a)
                  const real_type_1d_view_type& vol_wet_a,              // (nbin_a)
                  const real_type_1d_view_type& dens_dry_a,             // (nbin_a)
                  const real_type_1d_view_type& dens_wet_a,             // (nbin_a)
                  const real_type_1d_view_type& Dp_dry_a,               // (nbin_a)
                  const real_type_1d_view_type& Dp_wet_a,               // (nbin_a)
                  const real_type_1d_view_type& area_dry_a,             // (nbin_a)
                  const real_type_1d_view_type& area_wet_a,             // (nbin_a)
                  const real_type_1d_view_type& growth_factor,          // (nbin_a)
                  const real_type_1d_view_type& MDRH,                   // (nbin_a)
                  const real_type_1d_view_type& num_a,                  // (nbin_a)
                  const real_type_1d_view_type& kelvin,                 // (nbin_a)
                  const real_type_1d_view_type& sigma_soln,             // (nbin_a)
                  const real_type_1d_view_type& DpmV,                   // (nbin_a)
                  const real_type_1d_view_type& volume_a,               // (nbin_a)
                  const real_type_1d_view_type& water_a_up,             // (nbin_a)
                  const real_type_1d_view_type& water_a_hyst,           // (nbin_a)
                  const real_type_2d_view_type& df_gas_s,               // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& df_gas_l,               // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& df_gas_o,               // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& phi_volatile_s,         // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& phi_volatile_l,         // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& phi_volatile_o,         // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& flux_s,                 // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& flux_l,                 // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& flux_o,                 // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& Heff,                   // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& integrate_solid,        // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& integrate_liquid,       // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& integrate_total,        // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& volatile_s,             // (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& h_s_i_m,                // (nbin_a, ngas_volatile)
                  const real_type_1d_view_type& idry_case3a,            // (nbin_a)
                  const real_type_2d_view_type& Dg,                     // work (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& freepath,               // work (nbin_a, ngas_volatile)
                  const real_type_1d_view_type& delta_nh4,              // work (nbin_a)
                  const real_type_2d_view_type& sfc_a,                  // work (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& store,                  // work (nbin_a, naer)
                  const real_type_2d_view_type& aer_percent,            // work (nbin_a, naer)
                  const real_type_2d_view_type& na,                     // work (nbin_a, nanion)
                  const real_type_2d_view_type& nc,                     // work (nbin_a, ncation)
                  const real_type_2d_view_type& xeq_a,                  // work (nbin_a, nanion)
                  const real_type_2d_view_type& xeq_c,                  // work (nbin_a, ncation)
                  const real_type_2d_view_type& na_Ma,                  // work (nbin_a, nanion)
                  const real_type_2d_view_type& nc_Mc,                  // work (nbin_a, ncation)
                  const real_type_2d_view_type& molalities,             // work (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& xmol,                   // work (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& log_gam,                // work (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& jsalt_present,          // work (nbin_a, nsalt)
                  const real_type_2d_view_type& hsalt,                  // work (nbin_a, nsalt)
                  const real_type_2d_view_type& phi_salt,               // work (nbin_a, nsalt)
                  const real_type_2d_view_type& phi_salt_old,           // work (nbin_a, nsalt)
                  const real_type_2d_view_type& phi_bar,                // work (nbin_a, nsalt)
                  const real_type_2d_view_type& alpha_salt,             // work (nbin_a, nsalt)
                  const real_type_2d_view_type& sat_ratio,              // work (nbin_a, nsalt)
                  const real_type_2d_view_type& flux_sl,                // work (nbin_a, nsalt)
                  const real_type_2d_view_type& frac_salt_solid,        // work (nbin_a, nsalt)
                  const real_type_2d_view_type& frac_salt_liq,          // work (nbin_a, nsalt)
                  const real_type_2d_view_type& eleliquid,              // work (nbin_a, nelectrolyte)
                  const real_type_2d_view_type& tau_p,                  // work (nbin_a, nsalt)
                  const real_type_2d_view_type& tau_d,                  // work (nbin_a, nsalt)
                  const real_type_2d_view_type& gas_bin,                // work (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& total_species_bin,      // work (nbin_a, ngas_volatile)
                  const real_type_2d_view_type& hcl_net,                // work (nbin_a, 3)
                  const real_type_2d_view_type& nh3_net,                // work (nbin_a, 3)
                  const real_type_1d_view_type& aer_sum,                // work (nbin_a)
                  real_type& jASTEM_call,                               // thread-private
                  real_type& cumul_steps_ASTEM,                         // thread-private
                  real_type& isteps_ASTEM_max,                          // thread-private
                  real_type& jASTEM_fail,                               // thread-private
                  real_type& ieqblm_ASTEM,                              // thread-private
                  real_type& isteps_ASTEM,                              // thread-private
                  real_type& ieqblm_soa,                                // thread-private
                  real_type& isteps_SOA) {                              // thread-private

    // (MOSAIC also sets it_mosaic = it, a time index that only its prints read.)
    RH_pc = RH;                      // RH(%)
    aH2O = 0.01*RH_pc;               // aH2O (aerosol water activity)
    P_atm = pr_atm;                  // P(atm)
    T_K = te;                        // T(K)
    cair_mol_m3 = cair_molm3;        // air conc in mol/m3
    cair_mol_cc = cair_mol_m3*1.e-6; // air conc in mol/cc

    // (load_mosaic_parameters sets MOSAIC's constants, which are MosaicModelData here)

    initialize_mosaic_variables(member, mosaic, nbin_a, gas, mass_dry_a, electrolyte_solid, electrolyte_liquid,
                                electrolyte_total, activity, gam, gam_ratio, flux_s, flux_l, kg, phi_volatile_s,
                                phi_volatile_l, volatile_s, jaerosolstate, jphase, mc, ma);

    // update T and RH dependent constants. MOSAIC's update_thermodynamic_constants also
    // initializes aH2O_a(ibin) = aH2O, before molality_0 can change aH2O. The C++ one has
    // no per-particle arguments, so that is done here, first.
    Kokkos::parallel_for(Kokkos::TeamVectorRange(member, nbin_a), [&](const ordinal_type ibin) {
      aH2O_a(ibin) = aH2O; // initialize
    });
    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      update_thermodynamic_constants(mosaic, T_K, aH2O, log_gamZ, Keq_gl, Keq_ll, Kp_nh3, Kp_nh4no3, Kp_nh4cl,
                                     Keq_sg, Keq_sl, Po_soa, sat_soa, sigma_water, MDRH_T, Kp_nh4no3_0, Kp_nh4cl_0);
    });
    member.team_barrier();
    // every thread gets the values the single computed
    member.team_broadcast(aH2O, 0);
    member.team_broadcast(Kp_nh3, 0);
    member.team_broadcast(Kp_nh4no3, 0);
    member.team_broadcast(Kp_nh4cl, 0);
    member.team_broadcast(sigma_water, 0);
    member.team_broadcast(Kp_nh4no3_0, 0);
    member.team_broadcast(Kp_nh4cl_0, 0);

    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      map_mosaic_species_BOX(mosaic, 0.0, cair_mol_m3, cnn, gas, conv1a, conv1b, conv2a, conv2b);
    });
    member.team_barrier();
    member.team_broadcast(conv1a, 0);
    member.team_broadcast(conv1b, 0);
    member.team_broadcast(conv2a, 0);
    member.team_broadcast(conv2b, 0);

    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      overall_massbal_in(mosaic, nbin_a, gas, aer_total, tot_so4_in, tot_no3_in, tot_cl_in, tot_nh4_in,
                         tot_na_in, tot_ca_in, total_species);
    });
    member.team_barrier();

    MOSAIC_dynamic_solver(member, mosaic, nbin_a, dtchem, mGAS_AER_XFER, T_K, P_atm, RH_pc, sigma_water, aH2O,
                          Kp_nh4no3, Kp_nh4cl, Kp_nh4no3_0, Kp_nh4cl_0, Keq_ll, Keq_gl, Keq_sg, Keq_sl, log_gamZ,
                          MDRH_T, gas, total_species, tot_cl_in, sat_soa, sum_bin_s, sum_vdf_s, sum_vol_s,
                          avg_df_gas_s, kg, kel, delta_nh3_max, delta_hno3_max, delta_hcl_max, aer_solid,
                          aer_liquid, aer_total, electrolyte_solid, electrolyte_liquid, electrolyte_total,
                          electrolyte_sum_solid, electrolyte_sum_liquid, electrolyte_sum_total, epercent_solid,
                          epercent_liquid, epercent_total, ma, mc, gam, activity, gam_ratio, jaerosolstate, jphase,
                          jhyst_leg, aH2O_a, water_a, mass_dry_a, vol_dry_a, mass_wet_a, vol_wet_a, dens_dry_a,
                          dens_wet_a, Dp_dry_a, Dp_wet_a, area_dry_a, area_wet_a, growth_factor, MDRH, num_a,
                          kelvin, sigma_soln, DpmV, volume_a, water_a_up, water_a_hyst, df_gas_s, df_gas_l,
                          df_gas_o, phi_volatile_s, phi_volatile_l, phi_volatile_o, flux_s, flux_l, flux_o, Heff,
                          integrate_solid, integrate_liquid, integrate_total, volatile_s, h_s_i_m, idry_case3a,
                          Dg, freepath, delta_nh4, sfc_a, store, aer_percent, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc,
                          molalities, xmol, log_gam, jsalt_present, hsalt, phi_salt, phi_salt_old, phi_bar,
                          alpha_salt, sat_ratio, flux_sl, frac_salt_solid, frac_salt_liq, eleliquid, tau_p, tau_d,
                          gas_bin, total_species_bin, hcl_net, nh3_net, aer_sum, jASTEM_call, cumul_steps_ASTEM,
                          isteps_ASTEM_max, jASTEM_fail, ieqblm_ASTEM, isteps_ASTEM, ieqblm_soa, isteps_SOA);

    // (overall_massbal_out only computes and prints mass-balance diagnostics; it is not ported)

    // (the conversion factors this sets again are the same as above)
    Kokkos::single(Kokkos::PerTeam(member), [&]() {
      map_mosaic_species_BOX(mosaic, 1.0, cair_mol_m3, cnn, gas, conv1a, conv1b, conv2a, conv2b);
    });
    member.team_barrier();
  } // MOSAIC_BOX

#endif
