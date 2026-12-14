#ifndef __TCHEM_IMPL_MOSAIC_MESA_HPP__
#define __TCHEM_IMPL_MOSAIC_MESA_HPP__

  KOKKOS_INLINE_FUNCTION static
  void MESA_dissolve_small_salt(const MosaicModelData<DeviceType>& mosaic,
                                const ordinal_type& js,
                                const real_type_1d_view_type& aer_liquid,
                                const real_type_1d_view_type& aer_solid,
                                const real_type_1d_view_type& electrolyte_solid) {

    auto sum_nh4_solid = [&]() {
      return electrolyte_solid(mosaic.jnh4no3)  +
             electrolyte_solid(mosaic.jnh4cl)   +
         2.0*electrolyte_solid(mosaic.jnh4so4)  +
         3.0*electrolyte_solid(mosaic.jlvcite)  +
             electrolyte_solid(mosaic.jnh4hso4) +
             electrolyte_solid(mosaic.jnh4msa);
    };

    auto sum_so4_solid = [&]() {
      return electrolyte_solid(mosaic.jcaso4)   +
             electrolyte_solid(mosaic.jna2so4)  +
         2.0*electrolyte_solid(mosaic.jna3hso4) +
             electrolyte_solid(mosaic.jnahso4)  +
             electrolyte_solid(mosaic.jnh4so4)  +
         2.0*electrolyte_solid(mosaic.jlvcite)  +
             electrolyte_solid(mosaic.jnh4hso4) +
             electrolyte_solid(mosaic.jh2so4);
    };

    auto sum_na_solid = [&]() {
      return electrolyte_solid(mosaic.jnano3)   +
             electrolyte_solid(mosaic.jnacl)    +
         2.0*electrolyte_solid(mosaic.jna2so4)  +
         3.0*electrolyte_solid(mosaic.jna3hso4) +
             electrolyte_solid(mosaic.jnahso4)  +
             electrolyte_solid(mosaic.jnamsa);
    };

    auto sum_no3_solid = [&]() {
      return electrolyte_solid(mosaic.jnano3)  +
         2.0*electrolyte_solid(mosaic.jcano3)  +
             electrolyte_solid(mosaic.jnh4no3) +
             electrolyte_solid(mosaic.jhno3);
    };

    auto sum_cl_solid = [&]() {
      return electrolyte_solid(mosaic.jnacl)   +
         2.0*electrolyte_solid(mosaic.jcacl2)  +
             electrolyte_solid(mosaic.jnh4cl)  +
             electrolyte_solid(mosaic.jhcl);
    };

    auto sum_ca_solid = [&]() {
      return electrolyte_solid(mosaic.jcaso4)  +
             electrolyte_solid(mosaic.jcano3)  +
             electrolyte_solid(mosaic.jcacl2)  +
             electrolyte_solid(mosaic.jcaco3)  +
             electrolyte_solid(mosaic.jcamsa2);
    };

    if (js == mosaic.jnh4so4) {
      aer_liquid(mosaic.inh4_a) += 2.0*electrolyte_solid(js);
      aer_liquid(mosaic.iso4_a) +=     electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.inh4_a) = sum_nh4_solid();
      aer_solid(mosaic.iso4_a) = sum_so4_solid();

    } else if (js == mosaic.jlvcite) {
      aer_liquid(mosaic.inh4_a) += 3.0*electrolyte_solid(js);
      aer_liquid(mosaic.iso4_a) += 2.0*electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.inh4_a) = sum_nh4_solid();
      aer_solid(mosaic.iso4_a) = sum_so4_solid();

    } else if (js == mosaic.jnh4hso4) {
      aer_liquid(mosaic.inh4_a) += electrolyte_solid(js);
      aer_liquid(mosaic.iso4_a) += electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.inh4_a) = sum_nh4_solid();
      aer_solid(mosaic.iso4_a) = sum_so4_solid();

    } else if (js == mosaic.jna2so4) {
      aer_liquid(mosaic.ina_a)  += 2.0*electrolyte_solid(js);
      aer_liquid(mosaic.iso4_a) +=     electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ina_a)  = sum_na_solid();
      aer_solid(mosaic.iso4_a) = sum_so4_solid();

    } else if (js == mosaic.jna3hso4) {
      aer_liquid(mosaic.ina_a)  += 3.0*electrolyte_solid(js);
      aer_liquid(mosaic.iso4_a) += 2.0*electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ina_a)  = sum_na_solid();
      aer_solid(mosaic.iso4_a) = sum_so4_solid();

    } else if (js == mosaic.jnahso4) {
      aer_liquid(mosaic.ina_a)  += electrolyte_solid(js);
      aer_liquid(mosaic.iso4_a) += electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ina_a)  = sum_na_solid();
      aer_solid(mosaic.iso4_a) = sum_so4_solid();

    } else if (js == mosaic.jnh4no3) {
      aer_liquid(mosaic.inh4_a) += electrolyte_solid(js);
      aer_liquid(mosaic.ino3_a) += electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.inh4_a) = sum_nh4_solid();
      aer_solid(mosaic.ino3_a) = sum_no3_solid();

    } else if (js == mosaic.jnh4cl) {
      aer_liquid(mosaic.inh4_a) += electrolyte_solid(js);
      aer_liquid(mosaic.icl_a)  += electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.inh4_a) = sum_nh4_solid();
      aer_solid(mosaic.icl_a)  = sum_cl_solid();

    } else if (js == mosaic.jnano3) {
      aer_liquid(mosaic.ina_a)  += electrolyte_solid(js);
      aer_liquid(mosaic.ino3_a) += electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ina_a)  = sum_na_solid();
      aer_solid(mosaic.ino3_a) = sum_no3_solid();

    } else if (js == mosaic.jnacl) {
      aer_liquid(mosaic.ina_a) += electrolyte_solid(js);
      aer_liquid(mosaic.icl_a) += electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ina_a) = sum_na_solid();
      aer_solid(mosaic.icl_a) = sum_cl_solid();

    } else if (js == mosaic.jcano3) {
      aer_liquid(mosaic.ica_a)  +=     electrolyte_solid(js);
      aer_liquid(mosaic.ino3_a) += 2.0*electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ica_a)  = sum_ca_solid();
      aer_solid(mosaic.ino3_a) = sum_no3_solid();

    } else if (js == mosaic.jcacl2) {
      aer_liquid(mosaic.ica_a) +=     electrolyte_solid(js);
      aer_liquid(mosaic.icl_a) += 2.0*electrolyte_solid(js);
      electrolyte_solid(js) = 0.0;
      aer_solid(mosaic.ica_a) = sum_ca_solid();
      aer_solid(mosaic.icl_a) = sum_cl_solid();
    }

  } // MESA_dissolve_small_salt

  KOKKOS_INLINE_FUNCTION static
  void MESA_estimate_eleliquid(const MosaicModelData<DeviceType>& mosaic,
                               const real_type_1d_view_type& aer_liquid,
                               const real_type_1d_view_type& eleliquid,
                               const real_type_1d_view_type& electrolyte_liquid,
                               real_type& electrolyte_sum,
                               const real_type_1d_view_type& epercent,
                               const real_type_1d_view_type& na,
                               const real_type_1d_view_type& nc,
                               const real_type_1d_view_type& xeq_a,
                               const real_type_1d_view_type& xeq_c,
                               const real_type_1d_view_type& na_Ma,
                               const real_type_1d_view_type& nc_Mc,
                               const real_type_1d_view_type& store) {

    auto za             = mosaic.za.template view<DeviceType>();
    auto zc             = mosaic.zc.template view<DeviceType>();
    auto mw_a           = mosaic.mw_a.template view<DeviceType>();
    auto mw_c           = mosaic.mw_c.template view<DeviceType>();
    auto mw_electrolyte = mosaic.mw_electrolyte.template view<DeviceType>();

    // remove negative concentrations, if any
    for (ordinal_type iaer = 0; iaer < mosaic.naer; ++iaer) {
      aer_liquid(iaer) = max(0.0, aer_liquid(iaer));
    }

    // calculate sulfate ratio
    real_type XT = 0;
    calculate_XT(mosaic, aer_liquid, XT);

    ordinal_type icase;
    if (XT >= 2.0 || XT < 0.0) {
      icase = 1; // near neutral: acidity from HCl and/or HNO3
    } else {
      icase = 2; // acidic: acidity from excess SO4
    }

    for (ordinal_type je = 0; je < mosaic.nelectrolyte; ++je) {
      eleliquid(je) = 0.0;
    }

    if (icase == 1) {
      // SULFATE-POOR DOMAIN

      na(mosaic.ja_hso4) = 0.0;
      na(mosaic.ja_so4)  = aer_liquid(mosaic.iso4_a);
      na(mosaic.ja_no3)  = aer_liquid(mosaic.ino3_a);
      na(mosaic.ja_cl)   = aer_liquid(mosaic.icl_a);
      na(mosaic.ja_msa)  = aer_liquid(mosaic.imsa_a);

      nc(mosaic.jc_h)   = 0.0;
      nc(mosaic.jc_ca)  = aer_liquid(mosaic.ica_a);
      nc(mosaic.jc_na)  = aer_liquid(mosaic.ina_a);
      nc(mosaic.jc_nh4) = aer_liquid(mosaic.inh4_a);

      real_type cat_net =
          (2.0*na(mosaic.ja_so4) + na(mosaic.ja_no3) +
           na(mosaic.ja_cl)      + na(mosaic.ja_msa)) -
          (nc(mosaic.jc_h) + 2.0*nc(mosaic.jc_ca) +
           nc(mosaic.jc_nh4)    + nc(mosaic.jc_na));

      if (cat_net < 0.0) {
        nc(mosaic.jc_h) = 0.0;
      } else {
        nc(mosaic.jc_h) = cat_net;
      }

      real_type sum_naza = 0.0;
      for (ordinal_type ja = 0; ja < mosaic.nanion; ++ja) {
        sum_naza += na(ja) * za(ja);
      }

      real_type sum_nczc = 0.0;
      for (ordinal_type jc = 0; jc < mosaic.ncation; ++jc) {
        sum_nczc += nc(jc) * zc(jc);
      }

      if (sum_naza == 0.0 || sum_nczc == 0.0) {
        return;
      }

      for (ordinal_type ja = 0; ja < mosaic.nanion; ++ja) {
        xeq_a(ja) = na(ja) * za(ja) / sum_naza;
      }
      for (ordinal_type jc = 0; jc < mosaic.ncation; ++jc) {
        xeq_c(jc) = nc(jc) * zc(jc) / sum_nczc;
      }

      na_Ma(mosaic.ja_so4)  = na(mosaic.ja_so4)  * mw_a(mosaic.ja_so4);
      na_Ma(mosaic.ja_no3)  = na(mosaic.ja_no3)  * mw_a(mosaic.ja_no3);
      na_Ma(mosaic.ja_cl)   = na(mosaic.ja_cl)   * mw_a(mosaic.ja_cl);
      na_Ma(mosaic.ja_hso4) = na(mosaic.ja_hso4) * mw_a(mosaic.ja_hso4);
      na_Ma(mosaic.ja_msa)  = na(mosaic.ja_msa)  * mw_a(mosaic.ja_msa);

      nc_Mc(mosaic.jc_ca)  = nc(mosaic.jc_ca)  * mw_c(mosaic.jc_ca);
      nc_Mc(mosaic.jc_na)  = nc(mosaic.jc_na)  * mw_c(mosaic.jc_na);
      nc_Mc(mosaic.jc_nh4) = nc(mosaic.jc_nh4) * mw_c(mosaic.jc_nh4);
      nc_Mc(mosaic.jc_h)   = nc(mosaic.jc_h)   * mw_c(mosaic.jc_h);

      eleliquid(mosaic.jna2so4)  = (xeq_c(mosaic.jc_na)  * na_Ma(mosaic.ja_so4)  +
                                    xeq_a(mosaic.ja_so4)  * nc_Mc(mosaic.jc_na))  /
                                    mw_electrolyte(mosaic.jna2so4);

      eleliquid(mosaic.jnahso4)  = (xeq_c(mosaic.jc_na)  * na_Ma(mosaic.ja_hso4) +
                                    xeq_a(mosaic.ja_hso4) * nc_Mc(mosaic.jc_na))  /
                                    mw_electrolyte(mosaic.jnahso4);

      eleliquid(mosaic.jnamsa)   = (xeq_c(mosaic.jc_na)  * na_Ma(mosaic.ja_msa)  +
                                    xeq_a(mosaic.ja_msa)  * nc_Mc(mosaic.jc_na))  /
                                    mw_electrolyte(mosaic.jnamsa);

      eleliquid(mosaic.jnano3)   = (xeq_c(mosaic.jc_na)  * na_Ma(mosaic.ja_no3)  +
                                    xeq_a(mosaic.ja_no3)  * nc_Mc(mosaic.jc_na))  /
                                    mw_electrolyte(mosaic.jnano3);

      eleliquid(mosaic.jnacl)    = (xeq_c(mosaic.jc_na)  * na_Ma(mosaic.ja_cl)   +
                                    xeq_a(mosaic.ja_cl)   * nc_Mc(mosaic.jc_na))  /
                                    mw_electrolyte(mosaic.jnacl);

      eleliquid(mosaic.jnh4so4)  = (xeq_c(mosaic.jc_nh4) * na_Ma(mosaic.ja_so4)  +
                                    xeq_a(mosaic.ja_so4)  * nc_Mc(mosaic.jc_nh4)) /
                                    mw_electrolyte(mosaic.jnh4so4);

      eleliquid(mosaic.jnh4hso4) = (xeq_c(mosaic.jc_nh4) * na_Ma(mosaic.ja_hso4) +
                                    xeq_a(mosaic.ja_hso4) * nc_Mc(mosaic.jc_nh4)) /
                                    mw_electrolyte(mosaic.jnh4hso4);

      eleliquid(mosaic.jnh4msa)  = (xeq_c(mosaic.jc_nh4) * na_Ma(mosaic.ja_msa)  +
                                    xeq_a(mosaic.ja_msa)  * nc_Mc(mosaic.jc_nh4)) /
                                    mw_electrolyte(mosaic.jnh4msa);

      eleliquid(mosaic.jnh4no3)  = (xeq_c(mosaic.jc_nh4) * na_Ma(mosaic.ja_no3)  +
                                    xeq_a(mosaic.ja_no3)  * nc_Mc(mosaic.jc_nh4)) /
                                    mw_electrolyte(mosaic.jnh4no3);

      eleliquid(mosaic.jnh4cl)   = (xeq_c(mosaic.jc_nh4) * na_Ma(mosaic.ja_cl)   +
                                    xeq_a(mosaic.ja_cl)   * nc_Mc(mosaic.jc_nh4)) /
                                    mw_electrolyte(mosaic.jnh4cl);

      eleliquid(mosaic.jcamsa2)  = (xeq_c(mosaic.jc_ca)  * na_Ma(mosaic.ja_msa)  +
                                    xeq_a(mosaic.ja_msa)  * nc_Mc(mosaic.jc_ca))  /
                                    mw_electrolyte(mosaic.jcamsa2);

      eleliquid(mosaic.jcano3)   = (xeq_c(mosaic.jc_ca)  * na_Ma(mosaic.ja_no3)  +
                                    xeq_a(mosaic.ja_no3)  * nc_Mc(mosaic.jc_ca))  /
                                    mw_electrolyte(mosaic.jcano3);

      eleliquid(mosaic.jcacl2)   = (xeq_c(mosaic.jc_ca)  * na_Ma(mosaic.ja_cl)   +
                                    xeq_a(mosaic.ja_cl)   * nc_Mc(mosaic.jc_ca))  /
                                    mw_electrolyte(mosaic.jcacl2);

      eleliquid(mosaic.jh2so4)   = (xeq_c(mosaic.jc_h)   * na_Ma(mosaic.ja_hso4) +
                                    xeq_a(mosaic.ja_hso4) * nc_Mc(mosaic.jc_h))   /
                                    mw_electrolyte(mosaic.jh2so4);

      eleliquid(mosaic.jhno3)    = (xeq_c(mosaic.jc_h)   * na_Ma(mosaic.ja_no3)  +
                                    xeq_a(mosaic.ja_no3)  * nc_Mc(mosaic.jc_h))   /
                                    mw_electrolyte(mosaic.jhno3);

      eleliquid(mosaic.jhcl)     = (xeq_c(mosaic.jc_h)   * na_Ma(mosaic.ja_cl)   +
                                    xeq_a(mosaic.ja_cl)   * nc_Mc(mosaic.jc_h))   /
                                    mw_electrolyte(mosaic.jhcl);

      eleliquid(mosaic.jmsa)     = (xeq_c(mosaic.jc_h)   * na_Ma(mosaic.ja_msa)  +
                                    xeq_a(mosaic.ja_msa)  * nc_Mc(mosaic.jc_h))   /
                                    mw_electrolyte(mosaic.jmsa);

    } else { // SULFATE-RICH DOMAIN

      for (ordinal_type i = 0; i < mosaic.naer; ++i) store(i) = 0.0;

      store(mosaic.iso4_a) = aer_liquid(mosaic.iso4_a);
      store(mosaic.imsa_a) = aer_liquid(mosaic.imsa_a);
      store(mosaic.inh4_a) = aer_liquid(mosaic.inh4_a);
      store(mosaic.ina_a)  = aer_liquid(mosaic.ina_a);
      store(mosaic.ica_a)  = aer_liquid(mosaic.ica_a);

      // as in MOSAIC, this sets electrolyte(jcamsa2,jliquid,ibin), not eleliquid(jcamsa2)
      form_camsa2(mosaic, electrolyte_liquid, store);

      real_type sum_na_nh4 = store(mosaic.ina_a) + store(mosaic.inh4_a);
      real_type f_nh4, f_na;
      if (sum_na_nh4 > 0.0) {
        f_nh4 = store(mosaic.inh4_a) / sum_na_nh4;
        f_na  = store(mosaic.ina_a)  / sum_na_nh4;
      } else {
        f_nh4 = 0.0;
        f_na  = 0.0;
      }

      // form MSA electrolytes first
      if (sum_na_nh4 > store(mosaic.imsa_a)) {
        eleliquid(mosaic.jnh4msa) = f_nh4 * store(mosaic.imsa_a);
        eleliquid(mosaic.jnamsa)  = f_na  * store(mosaic.imsa_a);
        store(mosaic.inh4_a) -= eleliquid(mosaic.jnh4msa);
        store(mosaic.ina_a)  -= eleliquid(mosaic.jnamsa);
      } else {
        eleliquid(mosaic.jnh4msa) = store(mosaic.inh4_a);
        eleliquid(mosaic.jnamsa)  = store(mosaic.ina_a);
        eleliquid(mosaic.jmsa)    = store(mosaic.imsa_a) - sum_na_nh4;
        store(mosaic.inh4_a) = 0.0;
        store(mosaic.ina_a)  = 0.0;
      }

      if (store(mosaic.iso4_a) != 0.0) {

        real_type XT_d  = XT;
        real_type XNa_d = 1.0 + 0.5*store(mosaic.ina_a) / store(mosaic.iso4_a);
        real_type xdum  = store(mosaic.iso4_a) - store(mosaic.inh4_a);

        real_type dum    = 2.0*store(mosaic.iso4_a) - store(mosaic.ina_a);
        real_type XNH4_d;
        if (store(mosaic.inh4_a) > 0.0 && dum > 0.0) {
          XNH4_d = 2.0*store(mosaic.inh4_a) /
                   (2.0*store(mosaic.iso4_a) - store(mosaic.ina_a));
        } else {
          XNH4_d = 0.0;
        }

        if (store(mosaic.inh4_a) > 0.0) {

          if (XT_d >= XNa_d) {
            eleliquid(mosaic.jna2so4) = 0.5*store(mosaic.ina_a);

            if (XNH4_d >= 5.0/3.0) {
              eleliquid(mosaic.jnh4so4) = 1.5*store(mosaic.ina_a)
                                         - 3.0*xdum - store(mosaic.inh4_a);
              eleliquid(mosaic.jlvcite) = 2.0*xdum + store(mosaic.inh4_a)
                                         - store(mosaic.ina_a);
            } else if (XNH4_d >= 1.5) {
              eleliquid(mosaic.jnh4so4) = store(mosaic.inh4_a) / 5.0;
              eleliquid(mosaic.jlvcite) = store(mosaic.inh4_a) / 5.0;
            } else if (XNH4_d >= 1.0) {
              eleliquid(mosaic.jnh4so4)  = store(mosaic.inh4_a) / 6.0;
              eleliquid(mosaic.jlvcite)  = store(mosaic.inh4_a) / 6.0;
              eleliquid(mosaic.jnh4hso4) = store(mosaic.inh4_a) / 6.0;
            }

          } else if (XT_d > 1.0) {
            eleliquid(mosaic.jnh4so4)  = store(mosaic.inh4_a) / 6.0;
            eleliquid(mosaic.jlvcite)  = store(mosaic.inh4_a) / 6.0;
            eleliquid(mosaic.jnh4hso4) = store(mosaic.inh4_a) / 6.0;
            eleliquid(mosaic.jna2so4)  = store(mosaic.ina_a)  / 3.0;
            eleliquid(mosaic.jnahso4)  = store(mosaic.ina_a)  / 3.0;

          } else { // XT_d <= 1.0
            eleliquid(mosaic.jna2so4)  = store(mosaic.ina_a)  / 4.0;
            eleliquid(mosaic.jnahso4)  = store(mosaic.ina_a)  / 2.0;
            eleliquid(mosaic.jlvcite)  = store(mosaic.inh4_a) / 6.0;
            eleliquid(mosaic.jnh4hso4) = store(mosaic.inh4_a) / 2.0;
          }

        } else { // inh4_a == 0

          if (XT_d > 1.0) {
            eleliquid(mosaic.jna2so4) = store(mosaic.ina_a)  - store(mosaic.iso4_a);
            eleliquid(mosaic.jnahso4) = 2.0*store(mosaic.iso4_a) - store(mosaic.ina_a);
          } else {
            eleliquid(mosaic.jna2so4) = store(mosaic.ina_a) / 4.0;
            eleliquid(mosaic.jnahso4) = store(mosaic.ina_a) / 2.0;
          }

        }

      }
    }

    real_type sum_dum = 0.0;
    for (ordinal_type je = 0; je < mosaic.nelectrolyte; ++je) {
      sum_dum += eleliquid(je);
    }

    electrolyte_sum = sum_dum;

    if (sum_dum == 0.0) sum_dum = 1.0;
    for (ordinal_type je = 0; je < mosaic.nelectrolyte; ++je) {
      epercent(je) = 100.0 * eleliquid(je) / sum_dum;
    }

  } // MESA_estimate_eleliquid

  KOKKOS_INLINE_FUNCTION static
  void MESA(const MosaicModelData<DeviceType>& mosaic,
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
            real_type& aer_sum) {

    auto jsalt_index_view = mosaic.jsalt_index.template view<DeviceType>();
    auto jsulf_poor_view  = mosaic.jsulf_poor.template view<DeviceType>();
    auto jsulf_rich_view  = mosaic.jsulf_rich.template view<DeviceType>();

    real_type XT = 0.0;
    calculate_XT(mosaic, aer_total, XT);

    const real_type CRH = 0.35;

    // step 1: check if aH2O is below CRH (crystallization or efflorescence point)
    if (aH2O_a < CRH &&
        (XT > 1.0 || XT < 0.0) &&
        epercent_total(mosaic.jcano3) <= mosaic.ptol_mol_astem &&
        epercent_total(mosaic.jcacl2) <= mosaic.ptol_mol_astem) {
      jaerosolstate = static_cast<real_type>(mosaic.all_solid);
      jphase        = static_cast<real_type>(mosaic.jsolid);
      jhyst_leg     = static_cast<real_type>(mosaic.jhyst_lo);
      adjust_solid_aerosol(mosaic, aer_solid, aer_liquid, aer_total,
                           electrolyte_solid, electrolyte_liquid, electrolyte_total,
                           epercent_solid, epercent_liquid, epercent_total,
                           water_a, jphase, jhyst_leg);
      return;
    }

    // step 2: check for supersaturation/metastable state)
    if (static_cast<ordinal_type>(jhyst_leg) == mosaic.jhyst_up) {
      do_full_deliquescence(mosaic,
                            electrolyte_solid, electrolyte_liquid, electrolyte_total,
                            aer_solid, aer_liquid, aer_total);

      // calls to ions_to_electrolytes and compute_activities commented out in MOSAIC source
      // for Li and Lu surface tension

      real_type sum_soluble = 0.0;
      for (ordinal_type js = 0; js < mosaic.nsoluble; ++js)
        sum_soluble += electrolyte_total(js);

      const real_type solids = electrolyte_total(mosaic.jcaso4) +
                               electrolyte_total(mosaic.jcaco3) +
                               aer_total(mosaic.ioin_a);

      if (sum_soluble < 1.0e-15 && solids > 0.0) {
        jaerosolstate = static_cast<real_type>(mosaic.all_solid); // no soluble material present
        jphase        = static_cast<real_type>(mosaic.jsolid);
        adjust_solid_aerosol(mosaic, aer_solid, aer_liquid, aer_total,
                             electrolyte_solid, electrolyte_liquid, electrolyte_total,
                             epercent_solid, epercent_liquid, epercent_total,
                             water_a, jphase, jhyst_leg);
        // new wet mass and wet volume
        mass_wet_a    = mass_dry_a + water_a * 1.0e-3; // g/cc(air)
        vol_wet_a     = vol_dry_a  + water_a * 1.0e-3; // cc/cc(air) or m^3/m^3(air)
        growth_factor = (mass_dry_a > 0.0) ? mass_wet_a / mass_dry_a : 1.0; // mass growth factor
        return;
      } else if (sum_soluble > 0.0 && solids == 0.0) {
        // fully soluble
        jaerosolstate = static_cast<real_type>(mosaic.all_liquid);
        jhyst_leg     = static_cast<real_type>(mosaic.jhyst_up);
        jphase        = static_cast<real_type>(mosaic.jliquid);
        aerosol_water(mosaic, electrolyte_total, aH2O_a,
                      molalities, jaerosolstate, jphase, jhyst_leg, water_a);
        if (water_a < 0.0) {
          jaerosolstate = static_cast<real_type>(mosaic.all_solid); // no soluble material present
          jphase        = static_cast<real_type>(mosaic.jsolid);
          jhyst_leg     = static_cast<real_type>(mosaic.jhyst_lo);
          adjust_solid_aerosol(mosaic, aer_solid, aer_liquid, aer_total,
                               electrolyte_solid, electrolyte_liquid, electrolyte_total,
                               epercent_solid, epercent_liquid, epercent_total,
                               water_a, jphase, jhyst_leg);
        } else {
          adjust_liquid_aerosol(mosaic, aer_solid, aer_liquid, aer_total,
                                electrolyte_solid, electrolyte_liquid, electrolyte_total,
                                epercent_solid, epercent_liquid, epercent_total,
                                jphase, jhyst_leg);
          real_type gam_ratio = 0.0; // gam_ratio(ibin) in MOSAIC; not used here
          compute_activities(mosaic, molalities, xmol, aer_liquid, ma, mc_view,
                             Keq_ll, electrolyte_solid, electrolyte_liquid, electrolyte_total,
                             log_gam, log_gamZ, gam, activity,
                             jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a, gam_ratio);
        }
        // new wet mass and wet volume
        mass_wet_a    = mass_dry_a + water_a * 1.0e-3; // g/cc(air)
        vol_wet_a     = vol_dry_a  + water_a * 1.0e-3; // cc/cc(air) or m^3/m^3(air)
        growth_factor = (mass_dry_a > 0.0) ? mass_wet_a / mass_dry_a : 1.0; // mass growth factor
        return;
      }
    }

    // step 3: diagnose MDRH
    if (!(XT >= 0.0 && XT < 1.0)) { // excess sulfate domain - no MDRH exists 
      ordinal_type jdum = 0;
      for (ordinal_type js = 0; js < mosaic.nsalt; ++js) {
        jsalt_present(js) = 0; // default value - salt absent 
        if (epercent_total(js) > mosaic.ptol_mol_astem) {
          jsalt_present(js) = 1; // salt present
          jdum += jsalt_index_view(js);
        }
      }

      if (jdum == 0) {
        // no significant soluble material
        jaerosolstate = static_cast<real_type>(mosaic.all_solid); // no significant soluble material present
        jphase        = static_cast<real_type>(mosaic.jsolid);
        adjust_solid_aerosol(mosaic, aer_solid, aer_liquid, aer_total,
                             electrolyte_solid, electrolyte_liquid, electrolyte_total,
                             epercent_solid, epercent_liquid, epercent_total,
                             water_a, jphase, jhyst_leg);
        return;
      }

      const ordinal_type j_index = (XT >= 2.0 || XT < 0.0)
                                   ? jsulf_poor_view(jdum)
                                   : jsulf_rich_view(jdum);

      const real_type MDRH_val = MDRH_T(j_index - 1);

      if (aH2O_a * 100.0 < MDRH_val) {
        jaerosolstate = static_cast<real_type>(mosaic.all_solid);
        jphase        = static_cast<real_type>(mosaic.jsolid);
        jhyst_leg     = static_cast<real_type>(mosaic.jhyst_lo);
        adjust_solid_aerosol(mosaic, aer_solid, aer_liquid, aer_total,
                             electrolyte_solid, electrolyte_liquid, electrolyte_total,
                             epercent_solid, epercent_liquid, epercent_total,
                             water_a, jphase, jhyst_leg);
        return;
      }
    }

    // step 4: none of the above means it must be sub-saturated or mixed-phase
    do_full_deliquescence(mosaic,
                          electrolyte_solid, electrolyte_liquid, electrolyte_total,
                          aer_solid, aer_liquid, aer_total);
    MESA_PTC(mosaic,
             aer_liquid, aer_solid, aer_total,
             electrolyte_solid, electrolyte_liquid, electrolyte_total,
             epercent_liquid, epercent_solid, epercent_total,
             Keq_sl, Keq_ll, log_gamZ,
             jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a,
             mass_dry_a, vol_dry_a, mass_wet_a, vol_wet_a, growth_factor,
             electrolyte_sum_solid,
             jsalt_present, hsalt, phi_salt, phi_salt_old, phi_bar,
             alpha_salt, sat_ratio, flux_sl, frac_salt_solid, frac_salt_liq,
             eleliquid,
             store, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc, aer_percent,
             molalities, xmol, ma, mc_view, log_gam, gam, activity,
             tau_p, tau_d); // determines jaerosolstate

  } // MESA
        
  KOKKOS_INLINE_FUNCTION static
  void MESA_PTC(const MosaicModelData<DeviceType>& mosaic,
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
                real_type& electrolyte_sum_solid,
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
                const real_type_1d_view_type& tau_d) {

    auto mw_aer_mac     = mosaic.mw_aer_mac.template view<DeviceType>();
    auto mw_electrolyte = mosaic.mw_electrolyte.template view<DeviceType>();
    auto dens_aer_mac   = mosaic.dens_aer_mac.template view<DeviceType>();

    // initialize
    for (int js = 0; js < mosaic.nsalt; ++js) {
      hsalt(js)     = 0.0;
      sat_ratio(js) = 0.0;
      phi_salt(js)  = 0.0;
      flux_sl(js)   = 0.0;
      jsalt_present(js) = (epercent_total(js) > 1.0) ? 1.0 : 0.0;
    }

    real_type aer_H = (2.0 * aer_total(mosaic.iso4_a) +
                             aer_total(mosaic.ino3_a)  +
                             aer_total(mosaic.icl_a)   +
                             aer_total(mosaic.imsa_a)  +
                       2.0 * aer_total(mosaic.ico3_a)) -
                      (2.0 * aer_total(mosaic.ica_a)  +
                             aer_total(mosaic.ina_a)   +
                             aer_total(mosaic.inh4_a));
    aer_H = max(aer_H, 0.0);

    real_type mass_dry_a_loc = 0.0;
    // MOSAIC resets mass_dry_a here but not vol_dry_a, so the sum below adds to the old value
    real_type vol_dry_a_loc  = vol_dry_a;
    for (int iaer = 0; iaer < mosaic.naer; ++iaer) {
      mass_dry_a_loc += aer_total(iaer) * mw_aer_mac(iaer);
      vol_dry_a_loc  += aer_total(iaer) * mw_aer_mac(iaer) / dens_aer_mac(iaer);
    }
    mass_dry_a_loc = (mass_dry_a_loc + aer_H) * 1.0e-15;
    vol_dry_a_loc  = (vol_dry_a_loc  + aer_H) * 1.0e-15;
    mass_dry_a = mass_dry_a_loc;
    vol_dry_a  = vol_dry_a_loc;

    real_type mass_dry_salt = 0.0;
    for (int je = 0; je < mosaic.nsalt; ++je) {
      mass_dry_salt += electrolyte_total(je) * mw_electrolyte(je) * 1.0e-15;
    }

    real_type electrolyte_sum_liq_scratch = 0.0;
    real_type aer_sum_scratch             = 0.0;

    // commented code from MOSAIC source
    // !      call MESA_check_complete_dissolution(ibin,
    // !      &                                     mdissolved,
    // !     &                                     iconverge_flux)
    // !      if(mdissolved .eq. mYES .or. iconverge_flux .eq. mYES)then
    // !        return
    // !      endif

    // begin pseudo time continuation loop
    for (int itdum = 1; itdum <= mosaic.Nmax_MESA; ++itdum) {

      // compute new salt fluxes
      MESA_flux_salt(mosaic,
        aer_liquid, aer_solid, aer_total,
        electrolyte_solid, electrolyte_liquid, electrolyte_total,
        Keq_sl, Keq_ll,
        store, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc,
        electrolyte_sum_liq_scratch,
        epercent_liquid, aer_sum_scratch, aer_percent,
        molalities, xmol, ma, mc_view, log_gam, log_gamZ,
        gam, activity, eleliquid,
        jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a,
        jsalt_present,
        flux_sl, phi_salt, sat_ratio,
        frac_salt_solid, frac_salt_liq,
        electrolyte_sum_solid);

      // check convergence
      real_type iconverge_mass = 0.0;
      real_type iconverge_flux = 0.0;
      real_type idissolved     = 0.0;
      MESA_convergence_criterion(mosaic,
        electrolyte_solid, mass_dry_salt,
        phi_salt, flux_sl, aer_solid,
        iconverge_mass, iconverge_flux, idissolved);

      if (iconverge_mass == 1) {
        jaerosolstate = static_cast<real_type>(mosaic.all_solid);
        adjust_solid_aerosol(mosaic,
          aer_solid, aer_liquid, aer_total,
          electrolyte_solid, electrolyte_liquid, electrolyte_total,
          epercent_solid, epercent_liquid, epercent_total,
          water_a, jphase, jhyst_leg);
        growth_factor = 1.0;
        // (MOSAIC leaves mass_wet_a and vol_wet_a as they are here)
        return;

      } else if (iconverge_flux == 1) {
        jaerosolstate = static_cast<real_type>(mosaic.mixed);
        // mass_wet_a = mass_dry_a_loc + water_a * 1.0e-3;
        vol_wet_a  = vol_dry_a_loc  + water_a * 1.0e-3; // cc(aer)/cc(air) or m^3/m^3(air)
        if (mass_dry_a_loc > 0.0) {
          growth_factor = mass_wet_a / mass_dry_a_loc; // mass growth factor
        } else {
          growth_factor = 1.0;
        }

        if (idissolved == 1) {
          jaerosolstate = static_cast<real_type>(mosaic.all_liquid);
          // from MOSAIC source:
          // jhyst_leg(ibin) = jhyst_up  ! ! do this later (to avoid tripping kelvin iterations)
        } else {
          jaerosolstate = static_cast<real_type>(mosaic.mixed);
          jhyst_leg = static_cast<real_type>(mosaic.jhyst_lo);
        }

        // calculate epercent(jsolid) composition in mixed-phase aerosol
        real_type sum_dum = 0.0;
        for (int je = 0; je < mosaic.nelectrolyte; ++je) {
          if (electrolyte_solid(je) < 0.0) electrolyte_solid(je) = 0.0;
          sum_dum += electrolyte_solid(je);
        }
        electrolyte_sum_solid = sum_dum;
        if (sum_dum == 0.0) sum_dum = 1.0;
        for (int je = 0; je < mosaic.nelectrolyte; ++je) {
          epercent_solid(je) = 100.0 * electrolyte_solid(je) / sum_dum;
        }
        return;
      }

      // calculate hsalt(js) and time step
      real_type hsalt_min = 1.0e25;
      for (int js = 0; js < mosaic.nsalt; ++js) {
        const real_type phi_prod = phi_salt(js) * phi_salt_old(js);

        if (itdum > 1 && phi_prod > 0.0) {
          phi_bar(js) = (abs(phi_salt(js)) - abs(phi_salt_old(js))) /
                         alpha_salt(js); 
        } else {
          phi_bar(js) = 0.0; // oscillating, or phi_salt and/or phi_salt_old may be zero
        }

        if (phi_bar(js) < 0.0) { // good. phi getting lower. maybe able to take bigger alphas
          phi_bar(js) = max(phi_bar(js), (real_type)-10.0);
          const real_type alpha_fac = 3.0 * exp(phi_bar(js));
          alpha_salt(js) = min(alpha_fac * abs(phi_salt(js)), (real_type)0.9);
        } else if (phi_bar(js) > 0.0) { // bad - phi is getting bigger. so be conservative with alpha
          alpha_salt(js) = min(abs(phi_salt(js)), (real_type)0.5);
        } else { // very bad - phi is oscillating. be very conservative
          alpha_salt(js) = min(abs(phi_salt(js)) / 3.0, (real_type)0.5);
        }

        phi_salt_old(js) = phi_salt(js);

        if (flux_sl(js) > 0.0) {
          tau_p(js) = eleliquid(js) / flux_sl(js); // precipitation time scale
          if (tau_p(js) == 0.0) {
            hsalt(js)    = 1.e25;
            flux_sl(js)  = 0.0;
            phi_salt(js) = 0.0;
          } else {
            hsalt(js) = alpha_salt(js) * tau_p(js);
          }
        } else if (flux_sl(js) < 0.0) {
          tau_p(js) = -eleliquid(js)         / flux_sl(js); // precipitation time scale
          tau_d(js) = -electrolyte_solid(js) / flux_sl(js); // dissolution time scale
          if (tau_p(js) == 0.0) {
            hsalt(js) = alpha_salt(js) * tau_d(js);
          } else {
            hsalt(js) = alpha_salt(js) * min(tau_p(js), tau_d(js));
          }
        } else {
          hsalt(js) = 1.0e25;
        }

        hsalt_min = min(hsalt(js), hsalt_min);
      }

      // integrate electrolyte_solid
      for (int js = 0; js < mosaic.nsalt; ++js) {
        electrolyte_solid(js) += hsalt(js) * flux_sl(js);
      }

      // compute aer_solid from electrolyte_solid
      electrolytes_to_ions(mosaic, aer_solid, electrolyte_solid,
                           aer_sum_scratch, aer_percent);

      // compute new electrolyte_liquid from mass balance 
      for (int iaer = 0; iaer < mosaic.naer; ++iaer) {
        aer_liquid(iaer) = aer_total(iaer) - aer_solid(iaer);
      }

    } // end time continuation loop

    jaerosolstate = static_cast<real_type>(mosaic.mixed);
    jhyst_leg     = static_cast<real_type>(mosaic.jhyst_lo);
    mass_wet_a = mass_dry_a_loc + water_a * 1.e-3; // g/cc(air)
    vol_wet_a  = vol_dry_a_loc  + water_a * 1.e-3; // cc(aer)/cc(air) or m^3/m^3(air)
    if (mass_dry_a_loc > 0.0) {
      growth_factor = mass_wet_a / mass_dry_a_loc;
    } else {
      growth_factor = 1.0;
    }

  } // MESA_PTC

  KOKKOS_INLINE_FUNCTION static
  void MESA_convergence_criterion(const MosaicModelData<DeviceType>& mosaic,
                                  const real_type_1d_view_type& electrolyte_solid,
                                  const real_type& mass_dry_salt,
                                  const real_type_1d_view_type& phi_salt,
                                  const real_type_1d_view_type& flux_sl,
                                  const real_type_1d_view_type& aer_solid,
                                  real_type& iconverge_mass,
                                  real_type& iconverge_flux,
                                  real_type& idissolved) {

    auto mw_electrolyte = mosaic.mw_electrolyte.template view<DeviceType>();

    idissolved     = 0;

    // check mass convergence
    iconverge_mass = 0;

    // commented code from MOSAIC source
    // !      call electrolytes_to_ions(jsolid,ibin)
    // !      mass_solid = 0.0
    // !      do iaer = 1, naer
    // !        mass_solid = mass_solid +
    // !     &               aer(iaer,jsolid,ibin)*mw_aer_mac(iaer)*1.e-15	! g/cc(air)
    // !      enddo

    real_type mass_solid_salt = 0.0;
    for (int je = 0; je < mosaic.nsalt; ++je) {
      mass_solid_salt += electrolyte_solid(je) * mw_electrolyte(je) * 1.e-15;
    }

    // frac_solid = mass_solid/mass_dry_a(ibin)
    if (mass_dry_salt != 0.0) {
      real_type frac_solid = mass_solid_salt / mass_dry_salt;
      if (frac_solid >= 0.98) {
        iconverge_mass = 1; // mYES
        return;
      }
    }

    // check relative driving force convergence
    iconverge_flux = 1; // mYES
    for (int js = 0; js < mosaic.nsalt; ++js) {
      if (Kokkos::abs(phi_salt(js)) > mosaic.rtol_mesa) {
        iconverge_flux = 0; // mNO
        return;
      }
    }

    // check if all the fluxes are zero
    real_type sumflux = 0.0;
    for (int js = 0; js < mosaic.nsalt; ++js) {
      sumflux += Kokkos::abs(flux_sl(js));
    }

    const real_type crustal_solids = electrolyte_solid(mosaic.jcaco3) +
                                     electrolyte_solid(mosaic.jcaso4) +
                                     aer_solid(mosaic.ioin_a);

    if (sumflux == 0.0 && crustal_solids == 0.0) {
      idissolved = 1;
    }

  } // MESA_convergence_criterion

  KOKKOS_INLINE_FUNCTION static
  void MESA_flux_salt(const MosaicModelData<DeviceType>& mosaic,
                      const real_type_1d_view_type& aer_liquid,
                      const real_type_1d_view_type& aer_solid,
                      const real_type_1d_view_type& aer_total,
                      const real_type_1d_view_type& electrolyte_solid,
                      const real_type_1d_view_type& electrolyte_liquid,
                      const real_type_1d_view_type& electrolyte_total,
                      const real_type_1d_view_type& Keq_sl,
                      const real_type_1d_view_type& Keq_ll,
                      const real_type_1d_view_type& store,
                      const real_type_1d_view_type& na,
                      const real_type_1d_view_type& nc,
                      const real_type_1d_view_type& xeq_a,
                      const real_type_1d_view_type& xeq_c,
                      const real_type_1d_view_type& na_Ma,
                      const real_type_1d_view_type& nc_Mc,
                      real_type& electrolyte_sum_liq,
                      const real_type_1d_view_type& epercent_liquid,
                      real_type& aer_sum,
                      const real_type_1d_view_type& aer_percent,
                      const real_type_1d_view_type& molalities,
                      const real_type_1d_view_type& xmol,
                      const real_type_1d_view_type& ma,
                      const real_type_1d_view_type& mc,
                      const real_type_1d_view_type& log_gam,
                      const real_type_2d_view_type& log_gamZ,
                      const real_type_1d_view_type& gam,
                      const real_type_1d_view_type& activity,
                      const real_type_1d_view_type& eleliquid,
                      real_type& jaerosolstate,
                      real_type& jphase,
                      real_type& jhyst_leg,
                      real_type& aH2O_a,
                      real_type& water_a,
                      const real_type_1d_view_type& jsalt_present,
                      const real_type_1d_view_type& flux_sl,
                      const real_type_1d_view_type& phi_salt,
                      const real_type_1d_view_type& sat_ratio,
                      const real_type_1d_view_type& frac_salt_solid,
                      const real_type_1d_view_type& frac_salt_liq,
                      real_type& electrolyte_sum_solid) {

    // compute activitie and water content
    real_type XT = 0.0;        // MESA_estimate_eleliquid recomputes XT itself
    real_type gam_ratio = 0.0; // gam_ratio(ibin) in MOSAIC; not used here
    ions_to_electrolytes(mosaic, mosaic.jliquid,
                         aer_liquid, aer_solid, aer_liquid, aer_total,
                         store, electrolyte_liquid, electrolyte_solid, electrolyte_liquid,
                         na, nc, xeq_a, xeq_c, na_Ma, nc_Mc,
                         electrolyte_sum_liq, epercent_liquid, aer_sum, aer_percent, XT);
    
    compute_activities(mosaic, molalities, xmol, aer_liquid, ma, mc,
                       Keq_ll, electrolyte_solid, electrolyte_liquid, electrolyte_total,
                       log_gam, log_gamZ, gam, activity,
                       jaerosolstate, jphase, jhyst_leg, aH2O_a, water_a, gam_ratio);

    activity(mosaic.jna3hso4) = 0.0;

    if (water_a <= 0.0) {
      for (ordinal_type js = 0; js < mosaic.nsalt; ++js) {
        flux_sl(js) = 0.0;
      }
      return;
    }

    MESA_estimate_eleliquid(mosaic, aer_liquid, eleliquid, electrolyte_liquid, electrolyte_sum_liq,
                            epercent_liquid, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc, store);

    const real_type calcium = aer_liquid(mosaic.ica_a);

    // calculate % electrolyte composition in the solid and liquid phases
    real_type sum_salt = 0.0;
    for (ordinal_type js = 0; js < mosaic.nsalt; ++js) {
      sum_salt += electrolyte_solid(js);
    }
    electrolyte_sum_solid = sum_salt;
    if (sum_salt == 0.0) sum_salt = 1.0;
    for (ordinal_type js = 0; js < mosaic.nsalt; ++js) {
      frac_salt_solid(js) = electrolyte_solid(js) / sum_salt;
      frac_salt_liq(js)   = epercent_liquid(js) / 100.0;
    }

    // compute salt fluxes
    for (ordinal_type js = 0; js < mosaic.nsalt; ++js) {
      // compute new saturation ratio
      sat_ratio(js) = activity(js) / Keq_sl(js);
      // compute relative driving force
      phi_salt(js)  = (sat_ratio(js) - 1.0) / max(sat_ratio(js), 1.0);

      // check if too little solid-phase salt is trying to dissolve
      if (sat_ratio(js) < 1.0 &&
          frac_salt_solid(js) < 0.01 &&
          frac_salt_solid(js) > 0.0) {
        MESA_dissolve_small_salt(mosaic, js, aer_liquid, aer_solid, electrolyte_solid);
        MESA_estimate_eleliquid(mosaic, aer_liquid, eleliquid, electrolyte_liquid, electrolyte_sum_liq,
                                epercent_liquid, na, nc, xeq_a, xeq_c, na_Ma, nc_Mc, store);
        sat_ratio(js) = activity(js) / Keq_sl(js);
      }

      // compute flux
      flux_sl(js) = sat_ratio(js) - 1.0;

      // apply Heaviside function
      if ((sat_ratio(js) < 1.0 && electrolyte_solid(js) == 0.0) ||
          (calcium > 0.0 && frac_salt_liq(js) < 0.01) ||
          (calcium > 0.0 && jsalt_present(js) == 0)) {
        flux_sl(js)  = 0.0;
        phi_salt(js) = 0.0;
      }
    }

    // force cacl2 and cano3 fluxes to zero
    sat_ratio(mosaic.jcano3) = 1.0;
    phi_salt(mosaic.jcano3)  = 0.0;
    flux_sl(mosaic.jcano3)   = 0.0;

    sat_ratio(mosaic.jcacl2) = 1.0;
    phi_salt(mosaic.jcacl2)  = 0.0;
    flux_sl(mosaic.jcacl2)   = 0.0;

  } // MESA_flux_salt

#endif
