# Fermentation reactor class
class Fermentation_Reactor_CSTR(bst.Unit):
    
    _N_ins=3
    _N_outs=1

    def __init__(self, ID="", ins=None, outs=(), *, 
                 tau=12, T=298.15, P=101325):
         super().__init__(ID, ins, outs)
         self.tau = tau
         self.T = T
         self.P = P

    def _run(self):
         sugars_nitro, culture, recycle = self.ins
         effluent = self.outs[0]

         effluent.mix_from((sugars_nitro, culture, recycle))
         effluent.T = self.T
         effluent.P = self.P

         vol_tot = sugars_nitro.F_vol + culture.F_vol + recycle.F_vol
         mass_tot = sugars_nitro.F_mass + culture.F_mass + recycle.F_vol

         Q = effluent.F_vol
         V_working = Q * self.tau
         V_actual = V_working/0.7

         C_hmf = (sugars_nitro.imass["HMF"] + recycle.imass["HMF"])*self.tau/(V_actual)
         C_furf = (sugars_nitro.imass["Furfural"] + recycle.imass["Furfural"])*self.tau/(V_actual)
         components_C = ["Glucose", "Xylose", "Furfural", "HMF"]
         components_sugar = ["Glucose", "Xylose"]
         iteration = [0,1,2,3]
         carbon_wt = [0.4, 0.4, 0.635, 0.571]
         mC = sum(((sugars_nitro).imass[k] + (recycle).imass[k]) * carbon_wt[j] for k,j in zip(components_C, iteration))
         mN = ((sugars_nitro).imass["Ammonia"] + recycle.imass["Ammonia"]) * 0.83
         cn = mC/mN
         bacteria_loading = (culture.imass["Bacteria"] + recycle.imass["Bacteria"]) / sum((sugars_nitro.imass[str(chem)] + recycle.imass[str(chem)]) for chem in components_sugar)
         I = bacteria_loading
         cg = (sugars_nitro.imass["Glucose"] + recycle.imass["Glucose"])/(sugars_nitro.ivol["Glucose"] + recycle.ivol["Glucose"])

         print("C/N", ":", cn)

         k_hrt = 0.25 # 1/h
         a_slope = 0.70  # 1/h**2
         tau_ref = 8 # h
         kfurf = 0.01
         kHMF = 0.07
         cn_opt = 105
         s_cn = 10
         I_opt = 0.15 # kg/kg
         s_i = 0.08 
         k_gx = 500
         n_gx = 0.5

         a_ac = -0.2
         a_bu = 0.5
         a_et = -1.0

         b_ac_HRT = 0.2
         b_et_HRT = -0.2

         b_ac_inh = 0.6
         b_bu_inh = 0.3
         b_et_inh = 0.15

         tau_threshold = 18 # h

         kb = 0.015 # 1/h**mb
         k_amm = 0.01
         m_b = 1.5


         # split fractions
         Φ_inh = kHMF * C_hmf  + kfurf * C_furf
         Us_ac = a_ac + b_ac_HRT * np.log(self.tau/tau_ref) - b_ac_inh * Φ_inh
         Us_bu = a_bu - b_bu_inh * Φ_inh - b_bu_inh * Φ_inh
         Us_et = a_et + b_et_HRT * Φ_inh - b_et_inh * Φ_inh

         print('Phi_inh =', Φ_inh)
         print("C_hmf", C_hmf)
         print("C_furf", C_furf)

         print('Us_ac =', Us_ac)
         print('Us_bu =', Us_bu)
         print('Us_et =', Us_et)

         print('exp_ac =', np.exp(Us_ac))
         print('exp_bu =', np.exp(Us_bu))
         print('exp_et =', np.exp(Us_et))


         U_sugar = [Us_ac, Us_bu, Us_et]
         den = sum(np.exp(U) for U in U_sugar)
         print('den =', den)

         fg_ac = max((np.exp(Us_ac))/den, 0.1)
         fg_bu = max((np.exp(Us_bu))/den, 0.1)
         fg_et = max((np.exp(Us_et))/den, 0.1)
         
         fx_ac = fg_ac
         fx_bu = fg_bu
         fx_et = fg_et

         # Parameter factors
         F_base = 1 - np.exp(-k_hrt * self.tau)
         penalty = a_slope * np.maximum(0, self.tau - tau_threshold)
         F_hrt = F_base * np.exp(-penalty)  # Retention time
         F_cn = np.exp(-((np.log(cn/cn_opt))/s_cn)**2) # C/N concentration
         F_loading = np.exp(-((I - I_opt)/s_i)**2) # bacteria loading factor
         F_inh = np.exp(-(Φ_inh))  # inhibitory action
         F_mixg = 1  # glucose suppression
         F_mixX = 1/(1 + (cg/k_gx)**n_gx)  # xylose suppression

         print("Glucose =", cg)
         print("Innoculum_load", I)

         # total conversion calculation
         Xg_max = 0.90
         Xx_max = 0.75
         Xb_max = 0.95
         Xg_tot = Xg_max * F_hrt * F_cn * F_loading * F_inh * F_mixg
         Xx_tot = Xx_max * F_hrt * F_cn *F_loading * F_inh * F_mixX

         Xg_tot = np.clip(Xg_tot, 0.05, Xg_max)
         Xx_tot = np.clip(Xx_tot, 0.02, Xx_max)

         # original conversions
         Xg_ac = Xg_tot * fg_ac
         Xg_bu = Xg_tot * fg_bu
         Xg_et = Xg_tot * fg_et

         Xx_ac = Xx_tot * fx_ac
         Xx_bu = Xx_tot * fx_bu
         Xx_et = Xx_tot * fx_et


         # total sugar conversions
         Xg_tot = Xg_ac + Xg_bu + Xg_et
         Xx_tot = Xx_ac + Xx_bu + Xx_et

         X_bac = Xb_max * (1 - np.exp(-kb * self.tau**m_b))
         X_ammonia = 1 - np.exp(-k_amm * self.tau)        


         rxns = bst.ParallelReaction(
              [tmo.Reaction('Glucose + 2Water -> AceticAcid + 2CO2 + 4H2','Glucose', Xg_ac),
               tmo.Reaction('Glucose -> ButyricAcid +2CO2 +2H2', 'Glucose', Xg_bu),
               tmo.Reaction('Glucose + Water -> AceticAcid + Ethanol + 2CO2 + 2H2','Glucose', Xg_et),
               tmo.Reaction('3Xylose + 5Water -> 5AceticAcid + 5CO2 + 10H2', 'Xylose', Xx_ac),
               tmo.Reaction('3Xylose -> 2.5ButyricAcid + 5CO2 + 5H2', 'Xylose', Xx_bu),
               tmo.Reaction('3Xylose + 2Water -> 2AceticAcid + 4Ethanol + 5CO2 + 4H2', 'Xylose', Xx_et)])
         rxns(effluent)

         # bacteria consumption
         effluent.imass["Bacteria"] = (culture.imass["Bacteria"] + recycle.imass["Bacteria"]) * (1 - X_bac)
         effluent.imass["Ammonia"] = (sugars_nitro.imass["Ammonia"] + recycle.imass["Ammonia"]) * (1 - X_ammonia)

         self.design_results["Xg_tot"] = Xg_tot
         self.design_results["Xx_tot"] = Xx_tot
         self.design_results["Xg_ac"] = Xg_ac
         self.design_results["Xg_bu"] = Xg_bu
         self.design_results["Xg_et"] = Xg_et
         self.design_results["Xx_ac"] = Xx_ac
         self.design_results["Xx_bu"] = Xx_bu
         self.design_results["Xx_et"] = Xx_et

         self.design_results["FHRT"] = F_hrt
         self.design_results["FCN"] = F_cn
         self.design_results["F_load"] = F_loading
         self.design_results["Finh"] = F_inh
         self.design_results["Fmix"] = F_mixX

    def _design(self):
         effluent = self.outs[0]
         Q = effluent.F_vol
         V_working = Q * self.tau
         V_actual = V_working/0.7

         self.design_results['Residence time'] = self.tau
         self.design_results['Working volume'] = V_working
         self.design_results['Actual volume'] = V_actual
         self.design_results['Temperature'] = self.T
         self.design_results['Pressure'] = self.P

    def _cost(self):
         V = self.design_results["Actual volume"]
         C_V = 80000 * (V / 100)**0.6 if V>0 else 0
         C_Agitator = 30000 * (V / 100)**0.5 if V>0 else 0
         self.baseline_purchase_costs['Slurry enzymatic hydrolysis reactor'] = C_V + C_Agitator


# Neutralization class for HCL/NaOH CSTR
class Detox_NeutralCSTR_2(bst.Unit):
     _N_ins=1
     _N_outs=1

     def __init__(self, ID="", ins=None, outs=(), *, 
                 tau=2, P=101325):
         super().__init__(ID, ins, outs)
         self.tau = tau
         self.P = P
         
     def _run(self):
         feed_slurry = self.ins[0]
         effluent = self.outs[0]

         T_fixed = 300.15 # K
         cp = 4.0e3 # J/kg*K
         mcp_tot = (feed_slurry.F_mass/3600)*cp
         Q_sens = (feed_slurry.F_mass/3600)*cp*feed_slurry.T
         dH = -55.8e3 # J/mol
         mol_acid = feed_slurry.imol["HCl"]*1000/3600 # mol/s
         Q_rxn = -dH * mol_acid
         Q_cooling = max(Q_rxn + Q_sens - ((feed_slurry.F_mass/3600)*cp*T_fixed),0.0)

         # Reactor temp
         T_out = (Q_sens + Q_rxn)/mcp_tot
          


         effluent.copy_like(feed_slurry)
         effluent.T = T_out
         effluent.P = self.P

         X_acid = 0.90

         rxns = bst.Reaction(
              'HCl + NaOH -> NaCl + Water', 'HCl', X_acid)
         rxns(effluent)
         self.design_results["T_out"] = T_out
         self.design_results["Q_cool_W"] = Q_cooling 
         self.design_results["X_acid"] = X_acid

     def _design(self):
         effluent = self.outs[0]
         Q = effluent.F_vol
         V_working = Q * self.tau
         V_actual = V_working/0.8
         Q_cooling = self.design_results["Q_cool_W"]
         cp_w = 4180 # J/kg*K
         dT_cw = 5 # rise of water temp K


         cool_water_mass = Q_cooling/(cp_w*(dT_cw)) # kg/s
         cool_water_mass_daily = cool_water_mass*(3600*24)/1000 # t/day

         self.design_results['Residence time'] = self.tau
         self.design_results['Working volume'] = V_working
         self.design_results['Actual volume'] = V_actual
         self.design_results['Pressure'] = self.P
         self.design_results['cooling_water (t/d)'] = cool_water_mass_daily

     def _cost(self):
         V = self.design_results["Actual volume"]
         C_V = 80000 * (V / 100)**0.6 if V>0 else 0
         c_w_flow = self.design_results["cooling_water (t/d)"]
         C_Agitator = 30000 * (V / 100)**0.5 if V>0 else 0
         self.baseline_purchase_costs['Slurry neutralization reactor'] = C_V + C_Agitator
         c_w_price = 0.0005*1000 # USD/t
         self.add_OPEX = {'Cooling_cloak': c_w_flow*c_w_price} # USD/d
