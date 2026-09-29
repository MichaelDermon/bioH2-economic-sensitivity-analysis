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

# BioHydrogen production system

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
