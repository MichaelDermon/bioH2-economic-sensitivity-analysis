# PSA [Pressure Swing Adsorption] class
class PSA_Hydrogen(bst.Unit):
    
    _N_ins=1
    _N_outs=2

    def __init__(self, ID="", ins=None, outs=(), *, 
                 P_des=None, t_ads=3.0):  # Pa, min
         super().__init__(ID, ins, outs)
         self.P_des = P_des
         self.t_ads = t_ads

    def _run(self):
         gas = self.ins[0]
         hydrogen, tail_gas = self.outs

         hydrogen.empty()
         tail_gas.empty()

         hydrogen.copy_like(gas)
         tail_gas.copy_like(gas)


         polutants = ["CO2", "Water", "Ethanol"]
         y_imp = [gas.imol[str(chems)]/gas.F_mol for chems in polutants]
         Y_imp = sum(y_imp)

         # Gross H2 recovery after adsorption
         kt = 0.80 # 1/min
         kp = 1.35
         R_max_H = 0.995
         alpha = 0.10
         Rgross_hydrogen = R_max_H * (1- np.exp(-kt * self.t_ads)) * (1 - np.exp(-kp*(np.log(gas.P/self.P_des))) * (1 - alpha*Y_imp))

         # H2 loss due to purge term
         a2 = 0.08
         L_purge_H2 = 0.05 + a2 * Y_imp

         # Net H2 recovery
         Rnet_H2 = np.clip(Rgross_hydrogen * (1 - L_purge_H2), 0.0, 0.99)

         # Polutants adsorption
         it = [0,1,2]
         R_max = [0.995, 0.999, 0.97]
         k = [1.20, 2.0, 1.0]
         n = [0.85, 0.90, 0.70]
         R_ads = [R_max[i] * (1 - np.exp(-k[i]*self.t_ads)) * (1 - np.exp(-(gas.P/self.P_des)**n[i])) for i in it]
         

         # Product slip to hydrogen stream
         Slip = [1 - R_ads[j] for j in it]

         hydrogen.imol["Hydrogen"] = Rnet_H2 * gas.imol["Hydrogen"]
         tail_gas.imol["Hydrogen"] = gas.imol["Hydrogen"] - hydrogen.imol["Hydrogen"]

         for chem, j in zip(polutants, it):
             hydrogen.imol[str(chem)] = Slip[j] * gas.imol[str(chem)]
             tail_gas.imol[str(chem)] = R_ads[j] * gas.imol[str(chem)]

         self.design_results["Hydrogen_Gross"] = Rgross_hydrogen
         self.design_results["Polutant_adsorption"] = R_ads
         self.design_results["Hydrogen_Net"] = Rnet_H2
         self.design_results["L_purge"] = L_purge_H2     

    def _design(self):
        D = self.design_results
        gas = self.ins[0]
        hydrogen, tail_gas = self.outs
        H2_in = gas.imol["Hydrogen"]
        H2_out = hydrogen.imol["Hydrogen"]
        D["H2_recovery"] = (H2_out/H2_in) * 100
        D["H2_purity"] = (hydrogen.imol["Hydrogen"]/hydrogen.F_mol)*100


    def _cost(self):
        gas = self.ins[0]
        feed_flow = gas.F_mol
        P_ads = gas.P
        C0 = 100000 # USD
        n0 = 100 # kmol/hr

        C_psa = C0 * (feed_flow/n0)**0.65 * (P_ads/17)**0.2
        D = self.design_results
        D["capital_cost"] = C_psa
        self.baseline_purchase_costs['PSA'] = C_psa

class Absorption_Column(bst.Unit):
    
    _N_ins=3
    _N_outs=2

    def __init__(self, ID="", ins=None, outs=(), *, 
                 packed_height=4.0,  # m 
                 superficial_gas_velocity=1.2, P=None, pump_efficiency=0.75, T=None):  # m/s, Pa, K
         super().__init__(ID, ins, outs)
         self.packed_height = packed_height
         self.superficial_gas_velocity = superficial_gas_velocity
         self.P = P
         self.pump_efficiency = pump_efficiency
         self.T = T

    def _run(self):
         gas, liquid, recycle_gas = self.ins
         stripped_gas, rich_liquid = self.outs

         stripped_gas.empty()
         rich_liquid.empty()

         stripped_gas.copy_like(gas)
         rich_liquid.copy_like(liquid)

         L_over_G = liquid.F_mass/(gas.F_mass + recycle_gas.F_mass)
         iteration = [0,1,2,3]
         R_max_chems = [0.98, 0.92, 0.25, 0.002] # HCl, NH3, CO2, H2
         k_chems = [0.8, 0.5, 0.08, 0.002] # HCl, NH3, CO2, H2
         Z = self.packed_height
         R_chems = [R_max_chems[i] * (1 - np.exp(-k_chems[i] * (L_over_G) * Z)) for i in iteration]
         R_chems = [max(0, r) for r in R_chems]

             
         chems = ["HCl", "Ammonia", "CO2", "H2"]
         absorbed_gas = [(gas.imass[str(j)] + recycle_gas.imass[str(j)]) * R_chems[i] for (j,i) in zip(chems, iteration)]
         for chem, absorbed in zip(chems, iteration):
             stripped_gas.imass[str(chem)] -= absorbed_gas[absorbed]
             rich_liquid.imass[str(chem)] += absorbed_gas[absorbed]

         # column pressure drop
         pressure_drop_per_m = 500 # Pa
         dP = pressure_drop_per_m * self.packed_height
         stripped_gas.P = max(gas.P - dP, 1e4)
         stripped_gas.T = gas.T
         rich_liquid.P = liquid.P
         rich_liquid.T = liquid.T

         self.design_results["L_over_G"] = L_over_G

    def _design(self):
        gas, liquid, recycle_gas = self.ins
        D = self.design_results
        pressure_drop_per_m = 500 # Pa

        gas_flow_m3_hr = (gas.F_vol + recycle_gas.F_vol)
        liq_flow_kg_hr = liquid.F_mass

        ug_m_hr = self.superficial_gas_velocity * 3600
        area = max(gas_flow_m3_hr / ug_m_hr, 1e-9)
        diameter = np.sqrt(4.0 * area / pi)
        packing_volume = area * self.packed_height
        pressure_drop = pressure_drop_per_m * self.packed_height

        D['Gas flow'] = gas_flow_m3_hr
        D['Liquid flow'] = liq_flow_kg_hr
        D['Diameter'] = diameter
        D['Packed height'] = self.packed_height
        D['Packing volume'] = packing_volume
        D['Pressure drop'] = pressure_drop

        # simple pump duty estimate
        Q_m3_s = liquid.F_vol / 3600
        power_kW = Q_m3_s * pressure_drop / max(self.pump_efficiency, 1e-9) / 1000
        self.add_power_utility(power_kW)

    def _cost(self):
        D = self.design_results
        diameter = D['Diameter']
        height = D['Packed height']
        Vpack = D['Packing volume']
        liq_flow = max(self.ins[1].F_vol, 1e-6)

        self.baseline_purchase_costs['Tower shell'] = 20000 * max(diameter**1.2 * height, 0.5)
        self.baseline_purchase_costs['Packing'] = 2500 * max(Vpack, 0.2)
        self.baseline_purchase_costs['Mist eliminator'] = 5000 * max(diameter, 0.5)**0.8
        self.baseline_purchase_costs['Pump'] = 8000 * liq_flow**0.3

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

def naoh(hcl, loading=1.1):
    naoh = loading*hcl.imass["HCl"]
    water = naoh/0.5 - naoh
    return{
        "naoh": naoh*24/1000,
        "water": water*24/1000
    }
    
def HCL(bacteria, acid_fraction=0.13):
    hcl = acid_fraction*bacteria.imass["Bacteria"]
    water = hcl/0.3 - hcl
    return{
        "HCl": hcl*24/1000,
        "water": water*24/1000
    }
    
# Nitrogen concentration in feed function [AMMONIA]
def Nitrogen(non_N_feed, C_N, ammonia_wt=0.15):
    components = ["Glucose", "Xylose", "Furfural", "HMF"]
    iteration = [0,1,2,3]
    carbon_wt = [0.4, 0.4, 0.635, 0.571]
    mC = sum(non_N_feed.imass[k] * carbon_wt[j] for k,j in zip(components, iteration))
    mN_req = mC / C_N
    wN_solution = ammonia_wt * 0.83
    m_solution = mN_req / wN_solution
    m_NH3 = m_solution * ammonia_wt
    m_H20 = m_solution - m_NH3
    return {
        "ammonia": m_NH3*24/1000,
        "water": m_H20*24/1000
    }

# Mixed Bacteria Cultures
def Bacteria_func(inoculum_loading, substrate_flow):
    bacteria_flow = inoculum_loading * substrate_flow
    water_flow = (bacteria_flow/0.20) - bacteria_flow
    return {
        "bacteria": bacteria_flow*24/1000,
        "water": water_flow*24/1000
    }

# Enzymatic Hydrolysis Reactor 2nd STAGE
class STAGE_2EnzymaticHydrolysis_Reactor(bst.Unit):
    
    _N_ins=2
    _N_outs=1

    def __init__(self, ID="", ins=None, outs=(), *, 
                 tau=48, T=298.15, P=101325):
         super().__init__(ID, ins, outs)
         self.tau = tau
         self.T = T
         self.P = P
         
    def _run(self):
         solids, water = self.ins
         effluent = self.outs[0]

         effluent.mix_from((solids, water))
         effluent.T = self.T
         effluent.P = self.P

         enzyme_wtpc = (solids.imass["Enzyme"]/(solids.F_mass + water.F_mass))


         # Conversion ceilings
         X_cell_max = 0.95
         X_hemi_max = 0.78

         # Kinetics constants
         kc = 0.38
         kh = 0.11

         # Sensitivity 
         alpha = 0.05
         beta = 0.5

         # Inhibition constants [kg/m3]
         Ki_gc = 40.0
         Ki_xc = 60.0
         Ki_gh = 80.0
         Ki_xh = 30.0

         # Solids mass fraction
         pure_solids = ["Cellulose", "Hemicellulose", "Lignin", "Ash", "Extractives"]
         solid_mass_ = sum(solids.imass[str(ID)] for ID in pure_solids)/(solids.F_mass+water.F_mass)
         solid_ref = 0.30 # weight fraction
         alpha_penalty = 1.1
         f_min = 0.30
         k_d = 0.0175

         f_solids = max(f_min, 1 - alpha_penalty*max((solid_mass_ - solid_ref), 0))
         print("---- EH reactor debug ----")
         print("solids ID:", solids.ID)
         print("water ID:", water.ID)
         print("solids.F_mass =", solids.F_mass)
         print("water.F_mass  =", water.F_mass)
         print("solids.F_vol  =", solids.F_vol)
         print("water.F_vol   =", water.F_vol)
         print("effluent.F_mass =", effluent.F_mass)
         print("effluent.F_vol  =", effluent.F_vol)
         print("Glucose mass =", solids.imass["Glucose"])
         print("Xylose mass  =", solids.imass["Xylose"])
         print("mass denom =", solids.F_mass + water.F_mass)

         X_cellulose = X_cell_max*(1-np.exp(-kc*((enzyme_wtpc)**alpha)*self.tau))*(1/(1+(solids.imass["Glucose"]/solids.F_vol/(Ki_gc))+(solids.imass["Xylose"]/solids.F_vol/(Ki_xc))))*f_solids
         X_hemicellulose = X_hemi_max*(1-np.exp(-kh*((enzyme_wtpc)**beta)*self.tau))*(1/(1+(solids.imass["Xylose"]/solids.F_vol/(Ki_xh))+(solids.imass["Glucose"]/solids.F_vol/(Ki_gh))))*f_solids

         enzyme_active = (solids.imass["Enzyme"])*np.exp(-k_d*self.tau)
         effluent.imass["Enzyme"] = max(enzyme_active, 0)


         rxns = bst.ParallelReaction(
              [tmo.Reaction('Cellulose + Water -> Glucose', 'Cellulose', X_cellulose),
               tmo.Reaction('Hemicellulose + Water -> Xylose', 'Hemicellulose', X_hemicellulose)])
         rxns(effluent)

         self.design_results["Solid_mass_fraction"] = solid_mass_
         self.design_results["f_solids_penalty"] = f_solids
         self.design_results["X_cellulose"] = X_cellulose
         self.design_results["X_hemi"] = X_hemicellulose

    def _design(self):
         effluent = self.outs[0]
         Q = effluent.F_vol
         V_working = Q * self.tau
         V_actual = V_working/0.8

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


# Detoxification/Neutralization CSTR
class Detox_NeutralCSTR(bst.Unit):
     _N_ins=1
     _N_outs=1

     def __init__(self, ID="", ins=None, outs=(), *, base_to_acid=None, 
                 tau=1, P=None):
         super().__init__(ID, ins, outs)
         self.tau = tau
         self.base_to_acid = base_to_acid
         self.P = P
         
     def _run(self):
         feed_slurry = self.ins[0]
         effluent = self.outs[0]

         T_fixed = 308.15 # K
         cp = 4.0e3 # J/kg*K
         mcp_tot = (feed_slurry.F_mass/3600)*cp
         Q_sens = (feed_slurry.F_mass/3600)*cp*feed_slurry.T
         dH = -110e3 # J/mol
         mol_acid = feed_slurry.imol["H2SO4"]*1000/3600 # mol/s
         Q_rxn = -dH * mol_acid
         Q_cooling = max(Q_rxn + Q_sens - ((feed_slurry.F_mass/3600)*cp*T_fixed),0.0)

         # Reactor temp
         T_out = (Q_sens + Q_rxn)/mcp_tot
          


         effluent.copy_like(feed_slurry)
         effluent.T = T_out
         effluent.P = self.P

         S = max((self.base_to_acid/0.778),0) * np.exp(0.03*(effluent.T-303.15)) * (self.tau/30)**0.4

         X_furfural = 0.60 * (S**2/(0.80**2+S**2))
         X_HMF = 0.50 * (S**2/(0.90**2+S**2))
         X_xylose = 0.18 * (S**2.5/(1.0+S**2.5))
         X_glucose = 0.08 * (S**2.5/(1.20**2.5+S**2.5))
         X_acid = 0.92

         rxns = bst.ParallelReaction(
              [tmo.Reaction('H2SO4 + Ca(OH)2 -> CaSO4 + 2Water', 'H2SO4', X_acid),
               tmo.Reaction('Furfural -> Furfural_degraded', 'Furfural', X_furfural),
               tmo.Reaction("HMF -> HMF_degraded", "HMF", X_HMF),
               tmo.Reaction("Xylose -> Sugar_loss_prods", "Xylose", X_xylose),
               tmo.Reaction("Glucose -> Sugar_loss_prods", "Glucose", X_glucose)])
         rxns(effluent)
         self.design_results["S"] = S
         self.design_results["T_out"] = T_out
         self.design_results["Q_cool_W"] = Q_cooling 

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
         c_w_price = 0.0005*1000 # USD/kg
         self.add_OPEX = {'Cooling_cloak': c_w_flow*c_w_price} # USD




# Ca(OH)2 stream
def Base_stream(base_to_acid_ratio=None):  # kg base/ kg acid
    base_quantity = base_to_acid_ratio*((H_sol4-0).imass["H2SO4"])*24/1000
    water_quantity = (base_quantity/0.15) - base_quantity
    total_flow_rate = base_quantity + water_quantity

    return {
        "base_flow_rate": base_quantity,
        "base_to_acid_ratio": base_to_acid_ratio,
        "water_flow_rate": water_quantity
    }
    
# Enzymatic Hydrolysis Reactor

class EnzymaticHydrolysis_Reactor(bst.Unit):
    
    _N_ins=2
    _N_outs=1

    def __init__(self, ID="", ins=None, outs=(), *, enzyme_loading=0.02, 
                 tau=48, T=298.15, P=101325):
         super().__init__(ID, ins, outs)
         self.tau = tau
         self.enzyme_loading = enzyme_loading
         self.T = T
         self.P = P
         
    def _run(self):
         solids, enzyme = self.ins
         effluent = self.outs[0]

         effluent.mix_from((solids, enzyme))
         effluent.T = self.T
         effluent.P = self.P

         # Conversion ceilings
         X_cell_max = 0.95
         X_hemi_max = 0.78

         # Kinetics constants
         kc = 0.38
         kh = 0.11

         # Sensitivity 
         alpha = 0.05
         beta = 0.5

         # Inhibition constants [kg/m3]
         Ki_gc = 40.0
         Ki_xc = 60.0
         Ki_gh = 80.0
         Ki_xh = 30.0

         # Solids mass fraction
         pure_solids = ["Cellulose", "Hemicellulose", "Lignin", "Ash", "Extractives"]
         solid_mass_ = sum(solids.imass[str(ID)] for ID in pure_solids)/(solids.F_mass+enzyme.F_mass)
         solid_ref = 0.30 # weight fraction
         alpha_penalty = 1.2
         f_min = 0.30

         k_d = 0.0175 # 1/hr

         f_solids = max(f_min, 1 - alpha_penalty*max((solid_mass_ - solid_ref), 0))

         X_cellulose = X_cell_max*(1-np.exp(-kc*((self.enzyme_loading)**alpha)*self.tau))*(1/(1+(solids.imass["Glucose"]/solids.F_vol/(Ki_gc))+(solids.imass["Xylose"]/solids.F_vol/(Ki_xc))))*f_solids
         X_hemicellulose = X_hemi_max*(1-np.exp(-kh*((self.enzyme_loading)**beta)*self.tau))*(1/(1+(solids.imass["Xylose"]/solids.F_vol/(Ki_xh))+(solids.imass["Glucose"]/solids.F_vol/(Ki_gh))))*f_solids

         enzyme_active = (enzyme.imass["Enzyme"])*np.exp(-k_d*self.tau)
         effluent.imass["Enzyme"] = max(enzyme_active, 0)


         rxns = bst.ParallelReaction(
              [tmo.Reaction('Cellulose + Water -> Glucose', 'Cellulose', X_cellulose),
               tmo.Reaction('Hemicellulose + Water -> Xylose', 'Hemicellulose', X_hemicellulose)])
         rxns(effluent)

         self.design_results["Solid_mass_fraction"] = solid_mass_
         self.design_results["f_solids_penalty"] = f_solids
         self.design_results["X_cellulose"] = X_cellulose
         self.design_results["X_hemi"] = X_hemicellulose

    def _design(self):
         effluent = self.outs[0]
         Q = effluent.F_vol
         V_working = Q * self.tau
         V_actual = V_working/0.8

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


class Lumpy_PFR(bst.Unit):
    
    _N_ins=1
    _N_outs=1

    def __init__(self, ID="", ins=None, outs=(), *, tau=1, 
                 T=298.15, P=101325, dP=0, hydrolysis_rxns=None, degradation_rxns=None):
         super().__init__(ID, ins, outs)
         self.tau = tau
         self.T = T
         self.P = P
         self.dP = dP
         self.hydrolysis_rxns = hydrolysis_rxns
         self.degradation_rxns = degradation_rxns
    def _run(self):
         print("Acid reactor _run is executing")
         feed = self.ins[0]
         effluent = self.outs[0]

         effluent.copy_like(feed)
         effluent.T = self.T
         effluent.P = self.P - self.dP

         if self.hydrolysis_rxns:
              self.hydrolysis_rxns(effluent)
         if self.degradation_rxns:
              self.degradation_rxns(effluent)
    def _design(self):
         effluent = self.outs[0]
         Q = effluent.F_vol
         V_working = Q * self.tau
         V_total = V_working/0.8

         self.design_results['Residence time'] = self.tau
         self.design_results['Working volume'] = V_working
         self.design_results['Reactor volume'] = V_total
         self.design_results['Temperature'] = self.T
         self.design_results['Pressure'] = self.P
    def _cost(self):
         V = self.design_results["Reactor volume"]
         self.baseline_purchase_costs['Pretreatment acid reactor'] = 50000 * (V / 10)**0.6 if V > 0 else 0


# Required acid_water stream function
def sulfuric_acid_stock_needed_for_target(
    slurry_mass_flow,
    target_h2so4_wtfrac=0.017,
    acid_stock_wtfrac=0.93,
):
   
    if target_h2so4_wtfrac >= acid_stock_wtfrac:
        raise ValueError("Target acid concentration must be lower than stock acid concentration.")
    
    acid_stock_flow = (
        target_h2so4_wtfrac * slurry_mass_flow
        / (acid_stock_wtfrac - target_h2so4_wtfrac)
    )
    
    pure_h2so4 = acid_stock_wtfrac * acid_stock_flow
    water_from_stock = (1 - acid_stock_wtfrac) * acid_stock_flow
    
    return {
        "acid_stock_flow": acid_stock_flow,
        "pure_h2so4": pure_h2so4,
        "water_from_stock": water_from_stock,
    }


# Required Solid_Water for hydrolysis
def compute_enzyme_and_water(
    solids_stream,
    enzyme_loading,
    target_enzyme_wtfrac,
    enzyme_solution_wtfrac=0.20,
):

    m_biomass = (
        (solids_stream).imass['Cellulose']
        + (solids_stream).imass['Hemicellulose']
        + (solids_stream).imass['Lignin']
        + (solids_stream).imass['Ash']
        + (solids_stream).imass['Extractives']
    )

    m_enzyme = enzyme_loading * m_biomass

    m_enzyme_total = m_enzyme / enzyme_solution_wtfrac
    m_enzyme_water = m_enzyme_total - m_enzyme

    m_total = m_enzyme / target_enzyme_wtfrac


    return {
        "enzyme_stream":{
            "Enzyme": m_enzyme*24/1000,
            "Water": m_enzyme_water*24/1000
        }
    }

################################################# BioHydrogen production system ###############################################

def create_system():

  model_params = {
    "streams": {
        "feed_LCB": {
            "Water": (0.05, 0.20),
            "Cellulose": (0.30, 0.45),
            "Hemicellulose": (0.18, 0.30),
            "Lignin": (0.10, 0.22),
            "Ash": (0.02, 0.10),
            "Extractives": (0.03, 0.12),
        },
        "enzyme_stream": {
            "enzyme_loading_kg_per_kg_biomass": (0.01, 0.05),
        }
        #"hydrolysis": {
        #   "target_enzyme_wtfrac_in_CSTR": (0.002, 0.008)
        },
    

    "units": {
        "pretreatment": {
            "temperature_C": (130, 160),
            "residence_time_min": (30/60, 60/60),
            "target_H2SO4_wtfrac": (0.01, 0.03),
            "Cellulose_to_Glucose": (0.01, 0.10),
            "Hemicellulose_to_Xylose": (0.50, 0.95),
            "Xylose_to_Furfural": (0.00, 0.20),
            "Glucose_to_HMF": (0.00, 0.08),
            },

        "neutralization_Ca(OH)2": {
            "residence_time_min": (20/60, 100/60),
            "base_to_acid_ratio": (0.8, 1.5)
            },
        

        "fermentation": {
            "C-N": (60, 90),
            "inoculum_loading": (0.05, 0.25),  # t bacteria/ t sugars
            "HRT": (3, 20), # residence time
            #"split_recycle_fraction": (0.6, 0.9) # recycling split
            
            }
        },

    "economics": {  # USD/t
        "feedstock_price": (30, 90),
        "electricity_price": (0.05, 0.25),  # USD / kWh
        "H2SO4_dilute": (110, 200),
        "enzyme": (3000, 8000),
        "ca(oh)2": (90, 200),
        "ammonia": (600, 650),
        "bacteria": (10, 50),
        "acid_HCL": (150, 350),
        "NaOH": (700, 1000)
        },
  }
  bst.nbtutorial()

    base_chems = bst.Chemicals(
      ["Water", "Cellulose", "Hemicellulose", "Lignin", "Ash",
        "Glucose", "Xylose", "H2", "CO2", "AceticAcid", "ButyricAcid",
       "H2SO4", "Furfural", "HMF", "Ammonia", "Ca(OH)2", "CaSO4", "HCl", "NaOH",
       "Ethanol", "NaCl"]
       , db="BioSTEAM"
  )

    base_chems['Ca(OH)2'].Psat.add_method(lambda T: 0.0)
    base_chems['CaSO4'].Psat.add_method(lambda T: 0.0)

    base_chems['Ca(OH)2'].at_state('s')
    base_chems['CaSO4'].at_state('s')


    Extractives = tmo.Chemical.blank("Extractives", phase="s")
    Extractives.copy_models_from(base_chems.Lignin)
    Extractives.MW = base_chems.Lignin.MW

    Enzyme = tmo.Chemical("Enzyme", phase="l", Cp=1.25, rho=1350, default=True, 
                      MW=5000, 
                      search_db=False)

    Bacteria = tmo.Chemical.blank("Bacteria", phase="s")
    Bacteria.copy_models_from(Enzyme)
    Bacteria.MW = 7000

    Furfural_degraded = tmo.Chemical.blank("Furfural_degraded", formula="C5H6O3", phase="l")
    HMF_degraded = tmo.Chemical.blank("HMF_degraded", formula="C6H8O4", phase="l")
    Sugar_loss_products = tmo.Chemical.blank("Sugar_loss_prods", formula="C6H10O5", phase="l")

    Furfural_degraded.copy_models_from(base_chems.Furfural)
    HMF_degraded.copy_models_from(base_chems.HMF)
    Sugar_loss_products.copy_models_from(base_chems.Glucose)

    base_chems['H2'].at_state('g')
    base_chems['Ammonia'].at_state('g')
    base_chems['CO2'].at_state('g')
    base_chems['HCl'].at_state('g')

    Extractives.Hf         = 0.
    Furfural_degraded.Hf   = 0.
    HMF_degraded.Hf        = 0.
    Sugar_loss_products.Hf = 0.
    Bacteria.Hf            = 0.
    Enzyme.Hf              = 0.


    base_chems.extend([Extractives, Enzyme, Furfural_degraded, HMF_degraded, 
                   Sugar_loss_products, Bacteria])

    base_chems.compile()

    bst.settings.set_thermo(base_chems)

    solid_chemicals = ["Cellulose", "Hemicellulose", "Lignin", "Ash",
                   "Ca(OH)2", "CaSO4", "NaCl", "Extractives", "Enzyme", "Bacteria"]
    for chem_id in solid_chemicals:
        chem = bst.settings.chemicals[chem_id]
        chem.Hvap.add_model(0.)
        chem.Hvap.move_up_model_priority("USER_METHOD", 0)
        chem.Psat.add_model(0.)
        chem.Psat.move_up_model_priority("USER_METHOD", 0)
        chem.phase_ref = 's'
    
    
    # Process settings
    settings.CEPCI = 836.5
    settings.electricity_price = 0.156 # USD/kWh

    steam_utility = bst.settings.get_heating_agent('high_pressure_steam')
    steam_utility.T = 550
    cooling_utility = bst.settings.get_cooling_agent("cooling_water")
    cooling_utility.T = 295

    steam_utility.regeneration_price = 0.36/18 # USD/kg HPS
    cooling_utility.regeneration_price = 0.006606/18 # USD/kg water

    # Feed stream
    total_flow = 1500 # t/day
    feed_LCB = bst.Stream(ID="feed", units="t/d", Water=0.1*total_flow,
                  Cellulose=0.35*total_flow, 
                  Hemicellulose=0.25*total_flow, Lignin=0.15*total_flow, 
                  Ash=0.06*total_flow, Extractives=0.09*total_flow)
    feed_LCB.price = 0.045 # USD/kg

    # water recycle stream/make up
    recycled_waste_water = bst.Stream("recycled_water", thermo=base_chems)
    make_up_water = bst.Stream("make_up_water", Water=100, 
                           units="t/d", T=300.15)

    make_up_water.price = 1.5/1000 # USD/kg

########################### UNIT OPERATIONS ##########################

    # Magnetic separation 
    Magnetic_Sep = bst.units.MagneticSeparator("U101", feed_LCB)
    # Mechanical feed moving
    Conveying_B = bst.units.ConveyingBelt("U102", Magnetic_Sep-0)
    # Hammer Milling feed (Size Reduction)
    Hammer = bst.units.HammerMill("U103", Conveying_B-0)

    # Water mixer_slurry preparation
    Mixer_water = bst.units.Mixer("W201", ins=[recycled_waste_water, make_up_water], 
                              outs="total_water_flow")
    Mixer = bst.units.Mixer("M201", ins=[Hammer-0, Mixer_water-0], 
                        outs="washed_slurry")
    Separator = bst.units.Splitter("S201", ins=Mixer-0, 
                                       outs=["clean_slurry", "waste_solids"],
                                       split={"Ash": 0.03,
                                              "Extractives": 0.05,
                                              "Water": 0.99,
                                              "Cellulose": 0.9,
                                              "Hemicellulose": 0.92,
                                              "Lignin": 0.9
                                              }
                                              )
    Solid_waste = bst.units.ConveyingBelt("U104", Separator-1)
    sys = bst.System(path=(Magnetic_Sep, Conveying_B, Hammer, Mixer_water, Mixer,
                       Separator, Solid_waste))
    sys.simulate()
    results = sulfuric_acid_stock_needed_for_target(
          slurry_mass_flow=((Separator-0).F_mass)*24/1000,  
          target_h2so4_wtfrac=0.017,
          acid_stock_wtfrac=0.93,)

    # acid flow stream
    sulfuric_acid_dilute = bst.Stream(ID="Sulfuric_Water", units="t/d",
                                      H2SO4=results["pure_h2so4"],
                                      Water=results["water_from_stock"])
    sulfuric_acid_dilute.price = 0.11

    #Acid pretreatment reaction packages
    # Hydrolysis
    rxn1 = tmo.Reaction("Cellulose + Water -> Glucose", reactant="Cellulose", 
                        X=0.15, chemicals=base_chems)
    rxn2 = tmo.Reaction("Hemicellulose + Water -> Xylose", reactant="Hemicellulose",
                        X=0.742, chemicals=base_chems)


    # Degradation
    degr1 = tmo.Reaction("Xylose -> 3Water + Furfural", reactant="Xylose", 
                         X=0.1, chemicals=base_chems)
    degr2 = tmo.Reaction("Glucose -> 3Water + HMF", reactant="Glucose", 
                         X=0.04, chemicals=base_chems)

    hydrolysis_package = tmo.ParallelReaction([rxn1, rxn2])
    degradation_package = tmo.ParallelReaction([degr1, degr2])

    # Store dilute sulfuric acid
    T_H2SO4 = bst.units.StorageTank("T201", ins=sulfuric_acid_dilute, 
                                    tau=7*24, vessel_material="Carbon steel")


    # Mix slurry & H2SO4
    Mixer_2 = bst.units.Mixer("M202", ins=[Separator-0, T_H2SO4-0])
    # Pump solution
    P_sol = bst.units.Pump("P201", ins=Mixer_2-0, outs="pressurized sol", P=10e5)
    # Heat solution 
    H_sol = bst.units.HXutility("H201", P_sol-0, T=423.15)



    # Acid Reactor modelling
    Acid_reactor = Lumpy_PFR("R201", ins=H_sol-0, outs="pretreatment sugars", 
                            tau=40/60, T=423.15, P=10e5, dP=5e4, hydrolysis_rxns=hydrolysis_package,
                            degradation_rxns=degradation_package)

    # Flash design
    Flash1 = bst.units.Flash("F201", ins=Acid_reactor-0, outs=("vapor_stream",
                                                           "liquid_slurry_product"), 
                                                           T=420, P=9.5e5)


    H_sol1 = bst.units.HXutility("H202", Flash1-1, T=358.15)
    Valve = bst.units.IsenthalpicValve("V201", ins=H_sol1-0, outs="depressurized_slurry", P=101325, vle=True)
    Flash2 = bst.units.Flash("F202", ins=Valve-0, outs=("vapor_products", 
                                                    "liquid_products"), 
                                                    T=358, P=101325)
    Separator1 = bst.units.Splitter("S202", ins=Flash2-1, outs=["liquor_stream",
                                                             "wet_solids"],
                                                             split={"Glucose": 0.955,
                                                                    "Xylose": 0.965,
                                                                      "H2SO4": 0.98,
                                                                      "Water": 0.96,
                                                                      "HMF": 0.97,
                                                                      "Furfural": 0.966,
                                                                      "Lignin": 0.03,
                                                                      "Cellulose": 0.035,
                                                                      "Hemicellulose": 0.02,
                                                                      "Ash": 0.01,
                                                                      "Extractives": 0.03})

    sys = bst.System(path=(T_H2SO4, Mixer_2, P_sol, H_sol, Acid_reactor, Flash1, H_sol1,
                       Valve, Flash2, Separator1))
    sys.simulate()

    # Enzyme storage and stream
    Enzyme_results = compute_enzyme_and_water(
            (Separator1-1),
            enzyme_loading=0.02,
            target_enzyme_wtfrac=0.004,
            enzyme_solution_wtfrac=0.20,
        )

    # Solid stream treatment
    Conveying_B1 = bst.units.ConveyingBelt("C201", ins=Separator1-1)

    enzyme_stream = bst.Stream(ID="enzyme", units="t/d", Enzyme=Enzyme_results["enzyme_stream"]["Enzyme"],
                                Water=Enzyme_results["enzyme_stream"]["Water"])
    enzyme_stream.price = 2 # USD/kg
    T_enzyme = bst.units.StorageTank("T301", ins=enzyme_stream, tau=7*24)
    # Enzyme stream heating
    H_sol2 = bst.units.HXutility("H301", T_enzyme-0, T=323.15)
    # Solid stream cooling/heating
    H_sol3 = bst.units.HXutility("H302", Conveying_B1-0, T=323.15, outs="cooled_solid",
                                 thermo=base_chems)

    # Enzymatic Hydrolysis
    Enzymatic_CSTR = EnzymaticHydrolysis_Reactor("R301", ins=[H_sol3.outs[0], H_sol2.outs[0]], 
                                                 enzyme_loading=0.02,
                                                  T=324, P=101325)

    # Liquid stream handling (Liquor) (Acid Reactor exit)
    H_sol4 = bst.units.HXutility("H303", Separator1-0, T=313.15)

    sys = bst.System(path=(Conveying_B1, T_enzyme, H_sol2, H_sol3, Enzymatic_CSTR, H_sol4))
    sys.simulate()

    Base_results = Base_stream(0.7)
    CaOH2 = bst.Stream("CaOH2", phase="s", units="t/d")
    CaOH2.imass["Ca(OH)2"] = Base_results["base_flow_rate"]*1000/24
    added_water = bst.Stream("added_basewater", phase="l", units="t/d")
    added_water.imass["Water"] = Base_results["water_flow_rate"]*1000/24

    CaOH2.price = 0.1 # USD/kg

    # Mixing added water & base
    Mixer_4 = bst.units.Mixer("M301", ins=[added_water, CaOH2])

    Mixer_5 = bst.units.Mixer("M302", ins=[H_sol4-0, Mixer_4-0])

    sys = bst.System(path=(Mixer_4, Mixer_5))
    sys.simulate()

    # Neutralization / Detoxification unit
    Neutral_CSTR = Detox_NeutralCSTR("R302", ins=Mixer_5-0, base_to_acid=0.9, tau=90/60, P=101325)

    # Enzymatic Hydrolysis separation
    Separator2 = bst.units.Splitter("S301", ins=Enzymatic_CSTR-0, 
                                    outs=["enzymatic_solid", "enzymatic_liquid"], 
                                    split={"Water": 0.01,
                                           "Cellulose": 0.978,
                                           "Hemicellulose": 0.975,
                                           "Lignin": 0.989,
                                           "Ash": 0.988,
                                           "Glucose": 0.02,
                                           "Xylose": 0.03,
                                           "H2SO4": 0.03,
                                           "Furfural": 0.01,
                                           "HMF": 0.04,
                                           "Extractives": 0.989,
                                           "Enzyme": 0.995
                                           })

    # Neutralization products separation
    Separator3 = bst.units.Splitter("S302", ins=Neutral_CSTR-0, 
                                    outs=["neutral_solid", "neutral_liquid"],
                                    split={"Water": 0.009,
                                           "Cellulose": 0.99,
                                           "Hemicellulose": 0.988,
                                           "Lignin": 0.99,
                                           "Ash": 0.99,
                                           "Glucose": 0.01,
                                           "Xylose": 0.03,
                                           "H2SO4": 0.03,
                                           "Furfural": 0.01,
                                           "HMF": 0.05,
                                           "Ca(OH)2": 0.967,
                                           "CaSO4": 0.98,
                                           "Extractives": 0.99,
                                           "Furfural_degraded": 0.03,
                                           "HMF_degraded": 0.06,
                                           "Sugar_loss_prods": 0.008})

    # Combined liquid streams (neutral_liquid / enzymatic_liquid)
    Mixer_6 = bst.units.Mixer("M303", ins=[Separator2-1, Separator3-1])

    sys = bst.System(path=(Neutral_CSTR, Separator2, Separator3, Mixer_6))
    sys.simulate()

    # Second stage Enzymatic Hydrolysis
    water_stream_needed = bst.Stream("hydrolysis_water", units="t/d", Water=250)
    H_sol5 = bst.units.HXutility("H304", ins=water_stream_needed, T=324.15)
    Enzymatic_CSTR_2 = STAGE_2EnzymaticHydrolysis_Reactor(ID="R303", ins=[Separator2-0, H_sol5-0],
                                                    tau=24, T=325)
    Separator4 = bst.units.Splitter("S303", ins=Enzymatic_CSTR_2-0, outs=["2nd_solid_stream", "2nd_liquor"],
                                    split={"Water": 0.02,
                                           "Cellulose": 0.95,
                                           "Hemicellulose": 0.94,
                                           "Lignin": 0.989,
                                           "Ash": 0.99,
                                           "Glucose": 0.01,
                                           "Xylose": 0.03,
                                           "H2SO4": 0.02,
                                           "Furfural": 0.01,
                                           "HMF": 0.05,
                                           "Extractives": 0.97,
                                           "Enzyme": 0.985})
    Mixer_7 = bst.units.Mixer("M304", ins=[Separator4-1, Mixer_6-0])

    ## SOLIDS MIXTURE STREAM FROM ALL OPERATIONS BEFORE FERMENTATION

    water_for_solids = bst.Stream("slurry_water", Water=200, units="t/d")
    Mixer_8 = bst.units.Mixer("M305", ins=[Separator3-0, Separator4-0])
    Conveying_B2 = bst.units.ConveyingBelt("C302", ins=Mixer_8-0)
    Mixer_9 = bst.units.Mixer("M306", ins=[water_for_solids, Conveying_B2-0])

    sys = bst.System(path=( H_sol5, Enzymatic_CSTR_2, Separator4, Mixer_7, Mixer_8, Conveying_B2,
                           Mixer_9))
    sys.simulate()

    results_ammonia = Nitrogen(Mixer_7-0, 115)
    results_bacteria = Bacteria_func(0.12, sum((Mixer_7-0).imass[str(chem)] for chem in ["Glucose", "Xylose"]))

    
    # Ammonia storage
    ammonia = bst.Stream("ammonia", Ammonia= results_ammonia["ammonia"], Water=results_ammonia["water"], 
                     units="t/d")
    ammonia.price = 0.625 # USD/kg
    T_NH3 = bst.units.StorageTank("T302", ins=ammonia, tau=7*24)

    # Bacteria storage
    bacteria = bst.Stream("Bac", Bacteria= results_bacteria["bacteria"], Water=results_bacteria["water"],
                          units="t/d")
    bacteria.price = 0.025 # USD/kg
    T_bac = bst.units.StorageTank("T_303", ins=bacteria, tau=7*24)

    results_HCL = HCL(bacteria)

    # HCl storage
    hcl = bst.Stream("HCl", HCl=results_HCL["HCl"], Water=results_HCL["water"], units="t/d")
    hcl.price = 0.2 # USD/kg
    T_HCL = bst.units.StorageTank("T304", ins=hcl, tau=7*24)

    results_naoh = naoh(hcl)

    # NaOH storage
    naoh_stream = bst.Stream("NaOH", NaOH=results_naoh["naoh"], Water=results_naoh["water"],
                             units="t/d")
    naoh_stream.price = 0.85 # USD/kg
    T_NaOH = bst.units.StorageTank("T305", ins=naoh_stream, tau=7*24)

    # Fermentation recycle stream
    fermentation_recycle = bst.Stream("ferm_recycle", units="t/d")

    # Culture shock heating
    H_sol6 = bst.units.HXutility("H305", ins=T_bac-0, T=363.15)
    # Culture cooling
    H_sol7 = bst.units.HXutility("H306", ins=H_sol6-0, T=303.15)
    # Acid addition
    H_sol8 = bst.units.HXutility("H307", ins=T_HCL-0, T=303.15)
    Mixer_10 = bst.units.Mixer("M307", ins=[H_sol7-0, H_sol8-0])
    Mixer_11 = bst.units.Mixer("M308", ins=[Mixer_10-0, T_NaOH-0])

    # HCl neutralization
    Detox_acid = Detox_NeutralCSTR_2("R304", ins=Mixer_11-0)
    H_sol9 = bst.units.HXutility("H308", ins=Detox_acid-0, T=328.15)
    # Fermentation feed
    H_sol10 = bst.units.HXutility("H309", ins=T_NH3-0, T=328.15)
    H_sol11 = bst.units.HXutility("H310", ins=Mixer_7-0, T=328.15)
    Mixer_12 = bst.units.Mixer("M309", ins=[H_sol11-0, H_sol10-0])

    sys =bst.System(path=(T_NH3, T_bac, T_HCL, T_NaOH, H_sol6, H_sol7, H_sol8, Mixer_10, Mixer_11,
                          Detox_acid, H_sol9, H_sol10, H_sol11, Mixer_12))
    sys.simulate()

    # Gas recycle stream [Absorption_Column]
    gas_recycle_abs = bst.Stream("gas_recyle_str", units="t/d")
    # Fermentation process
    Fermentation = Fermentation_Reactor_CSTR(ins=[Mixer_12-0, H_sol9-0, fermentation_recycle],
                                             tau=17, T=320.15)
    H_sol12 = bst.units.HXutility("H311", ins=Fermentation-0, T=298)
    Flash3 = bst.units.Flash("F301", ins=H_sol12-0, T=298, P=101325, outs=["vapor_ferm", "liquid_ferm"])
    Separator5 = bst.units.Splitter("S304", ins=Flash3-1, outs=("fermentation_feed", "ferm_water_containing"),
                                    split=0.60) # Here the produced Volatile Fatty Acids [VFA] 
                                                # are being purged. Other TEA's should proceed to downstream
    H_sol13 = bst.units.HXutility("H312", ins=Separator5-0, T=320, outs=fermentation_recycle)
    # Gas feed compression
    Compressor1 = bst.units.IsentropicCompressor("I301", ins=Flash3-0, P=2.5*101325)

    # Water stream for absorption
    water_for_absorption = bst.Stream(units="t/d", Water=200, T=298.15, P=101325)
    # Absorption column
    Absorption = Absorption_Column("Abs301", ins=[Compressor1-0, water_for_absorption, gas_recycle_abs],
                                   P=(Compressor1-0).P, T=((Compressor1-0).T + (water_for_absorption).T)/2)
    # Exit gas stream split
    Separator6 = bst.units.Splitter("S305", ins=Absorption-0, outs=["recycle_stream", "wet_stripped_gas"],
                                    split=0.1)
    Compressor2 = bst.units.IsentropicCompressor("I302", ins=Separator6-0, outs=gas_recycle_abs, P=2.5*101325)

    # Wet gas stream treatment [before PSA]
    # Wet gas cooling to ambient
    H_sol14 = bst.units.HXutility("H313", ins=Separator6-1, T=300)
    # Compressing dehydrated gas
    Compressor3 = bst.units.IsentropicCompressor("I303", ins=H_sol14-0, outs="compressed_gas_feed", 
                                                 P=17*101325)
    H_sol15 = bst.units.HXutility("H314", ins=Compressor3-0, T=315)

    # Pressure Swing Adsorption Unit [Hydrogen Separation]
    Psa_system = PSA_Hydrogen("PS401", ins=(H_sol15-0), P_des=1.5*101325)

    # Total path simulation
    path = (Magnetic_Sep, Conveying_B, Hammer, Mixer_water, Mixer,
            Separator, Solid_waste, T_H2SO4, Mixer_2, P_sol, H_sol, Acid_reactor,
            Flash1, H_sol1, Valve, Flash2, Separator1, Conveying_B1, T_enzyme, H_sol2, H_sol3, Enzymatic_CSTR,
            H_sol4, Mixer_4, Mixer_5, Neutral_CSTR, Separator2, Separator3, Mixer_6, H_sol5, Enzymatic_CSTR_2,
            Separator4, Mixer_7, Mixer_8, Conveying_B2, Mixer_9, T_NH3, T_bac, T_HCL, 
            T_NaOH, H_sol6, H_sol7, H_sol8, Mixer_10, Mixer_11, Detox_acid, H_sol9, H_sol10, H_sol11, Mixer_12,
            Fermentation, H_sol12, Flash3, Separator5, H_sol13, Compressor1, Absorption, Separator6, Compressor2,
            H_sol14, Compressor3, H_sol15, Psa_system 
            )
    sys = bst.System(path=path, recycle=[fermentation_recycle, gas_recycle_abs])
    sys.simulate()

############################################ Simulation in Biosteam End ####################################################
