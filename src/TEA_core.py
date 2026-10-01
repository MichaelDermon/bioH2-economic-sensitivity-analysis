# Technoeconomic Analysis of BioH2 production


class BiohydrogenTEA(bst.TEA):
    """
    Parameters
    ----------
    system : System
        Should contain feed and product streams.
    IRR : float
        Internal rate of return (fraction).
    duration : tuple[int, int]
        Start and end year of venture (e.g. (2018, 2038)).
    depreciation : str
        'MACRS' + number of years (e.g. 'MACRS7').
    operating_days : float
        Number of operating days per year.
    income_tax : float
        Combined federal and state income tax rate (fraction).
    lang_factor : float
        Lang factor for getting fixed capital investment from
        total purchase cost. If no lang factor, estimate capital investment
        using bare module factors.
    startup_schedule : tuple[float]
        Startup investment fractions per year
        (e.g. (0.5, 0.5) for 50% capital investment in the first year and 50%
        investment in the second).
    WC_over_FCI : float
        Working capital as a fraction of fixed capital investment.
    labor_cost : float
        Total labor cost (USD/yr).
    fringe_benefits : float
        Cost of fringe benefits as a fraction of labor cost.
    property_tax : float
        Fee as a fraction of fixed capital investment.
    property_insurance : float
        Fee as a fraction of fixed capital investment.
    supplies : float
        Yearly fee as a fraction of labor cost.
    maintenance : float
        Yearly fee as a fraction of fixed capital investment.
    administration : float
        Yearly fee as a fraction of fixed capital investment.

    References
    ----------
    .. bioSTEAM library webiste

    """

    def __init__(self, system, IRR, duration, depreciation, income_tax,
                 operating_days, lang_factor, construction_schedule, WC_over_FCI,
                 labor_cost, fringe_benefits, property_tax,
                 property_insurance, supplies, maintenance, administration):
        # Huang et. al. does not take into account financing or startup
        # so these parameters are 0 by default
        super().__init__(system, IRR, duration, depreciation, income_tax,
                         operating_days, lang_factor, construction_schedule,
                         startup_months=0, startup_FOCfrac=0, startup_VOCfrac=0,
                         startup_salesfrac=0, finance_interest=0, finance_years=0,
                         finance_fraction=0, WC_over_FCI=WC_over_FCI)
        self.labor_cost = labor_cost
        self.fringe_benefits = fringe_benefits
        self.property_tax = property_tax
        self.property_insurance = property_insurance
        self.supplies= supplies
        self.maintenance = maintenance
        self.administration = administration

    # The abstract _DPI method should take installed equipment cost
    # and return the direct permanent investment. Huang et. al. assume
    # these values are equal
    def _DPI(self, installed_equipment_cost):
        return installed_equipment_cost

    # The abstract _TDC method should take direct permanent investment
    # and return the total depreciable capital. Huang et. al. assume
    # these values are equal
    def _TDC(self, DPI):
        return DPI

    # The abstract _FCI method should take total depreciable capital
    # and return the fixed capital investment. Again, Huang et. al.
    # assume these values are equal.
    def _FCI(self, TDC):
        return TDC

    # The abstract _FOC method should take fixed capital investment
    # and return the fixed operating cost.
    def _FOC(self, FCI):
        return (FCI*(self.property_tax + self.property_insurance
                     + self.maintenance + self.administration)
                + self.labor_cost*(1+self.fringe_benefits+self.supplies)
               )



# NPV value calculation from LHS samples

def set_param(row, system, unit1, unit2, unit3,
              unit4, unit5, unit6, unit7, unit8,
              unit9, unit10, unit11, unit12, unit13, unit14):                           
                                                # unit1 -> sulfuric_acid_dialute
                                                # unit2 -> enzyme_stream
                                                # unit3 -> Enzymatic_CSTR
                                                # unit4 -> feed_LCB
                                                # unit5 -> Acid_reactor
                                                # unit6 -> Neutral_CSTR
                                                # unit7 -> ammonia
                                                # unit8 -> bacteria
                                                # unit9 -> Fermentation
                                                # unit10 -> Separator5
                                                # unit11 -> CaOH2 stream
                                                # unit12 -> HCl stream
                                                # unit13 -> NaOH stream
                                                # unit14 -> H_sol (Heat_Exchanger)
    # electricity
    settings.electricity_price = row["economics.electricity_price"]
    # feed
    unit4.price = row["economics.feedstock_price"]/1000  # /kg
    # H2SO4
    unit1.price = row["economics.H2SO4_dilute"]/1000
    # enzyme
    unit2.price = row["economics.enzyme"]/1000
    # CaOH2
    unit11.price = row["economics.ca(oh)2"]/1000
    # ammonia
    unit7.price = row["economics.ammonia"]/1000
    # bacteria
    unit8.price = row["economics.bacteria"]/1000
    # HCl
    unit12.price = row["economics.acid_HCL"]/1000
    # NaOH 
    unit13.price = row["economics.NaOH"]/1000
    # H2SO4 stream
    results = sulfuric_acid_stock_needed_for_target(slurry_mass_flow=((Separator-0).F_mass)*24/1000, 
                                                    target_h2so4_wtfrac=row["units.pretreatment.target_H2SO4_wtfrac"],
                                                    acid_stock_wtfrac=0.93)
    unit1.imass["H2SO4"] = results["pure_h2so4"]
    unit1.imass["Water"] = results["water_from_stock"]
    # Enzyme stream
    Enzyme_results = compute_enzyme_and_water(
    (Separator1-1),
    enzyme_loading=row["streams.enzyme_stream.enzyme_loading_kg_per_kg_biomass"],
    target_enzyme_wtfrac=0.004,
    enzyme_solution_wtfrac=0.20)

    unit2.imass["Enzyme"] = Enzyme_results["enzyme_stream"]["Enzyme"]*1000/24
    unit2.imass["Water"] = Enzyme_results["enzyme_stream"]["Water"]*1000/24

    unit3.enzyme_loading = row["streams.enzyme_stream.enzyme_loading_kg_per_kg_biomass"] 

    unit4.imass["Water"] = row["streams.feed_LCB.Water"]*total_flow*1000/24
    unit4.imass["Cellulose"] = row["streams.feed_LCB.Cellulose"]*total_flow*1000/24
    unit4.imass["Hemicellulose"] = row["streams.feed_LCB.Hemicellulose"]*total_flow*1000/24
    unit4.imass["Lignin"] = row["streams.feed_LCB.Lignin"]*total_flow*1000/24
    unit4.imass["Ash"] = row["streams.feed_LCB.Ash"]*total_flow*1000/24
    unit4.imass["Extractives"] = row["streams.feed_LCB.Extractives"]*total_flow*1000/24

    rxn1 = tmo.Reaction("Cellulose + Water -> Glucose", reactant="Cellulose", 
                    X=row["units.pretreatment.Cellulose_to_Glucose"], chemicals=base_chems)
    rxn2 = tmo.Reaction("Hemicellulose + Water -> Xylose", reactant="Hemicellulose",
                    X=row["units.pretreatment.Hemicellulose_to_Xylose"], chemicals=base_chems)


    degr1 = tmo.Reaction("Xylose -> 3Water + Furfural", reactant="Xylose", 
                     X=row["units.pretreatment.Xylose_to_Furfural"], chemicals=base_chems)
    degr2 = tmo.Reaction("Glucose -> 3Water + HMF", reactant="Glucose", 
                     X=row["units.pretreatment.Glucose_to_HMF"], chemicals=base_chems)

    hydrolysis_package = tmo.ParallelReaction([rxn1, rxn2])
    degradation_package = tmo.ParallelReaction([degr1, degr2])
    
    unit5.tau = row["units.pretreatment.residence_time_min"]
    unit14.T = row["units.pretreatment.temperature_C"] + 273
    unit5.T = row["units.pretreatment.temperature_C"] + 273  # Kelvin
    unit5.hydrolysis_rxns = hydrolysis_package
    unit5.degradation_rxns = degradation_package
    
    unit6.base_to_acid = row["units.neutralization_Ca(OH)2.base_to_acid_ratio"]
    unit6.tau = row["units.neutralization_Ca(OH)2.residence_time_min"]
    
    results_ammonia = Nitrogen(Mixer_7-0, row["units.fermentation.C-N"])
    results_bacteria = Bacteria_func(row["units.fermentation.inoculum_loading"], sum((Mixer_7-0).imass[str(chem)] for chem in ["Glucose", "Xylose"]))
    
    unit7.imass["Ammonia"] = results_ammonia["ammonia"]*1000/24
    unit7.imass["Water"] = results_ammonia["water"]*1000/24

    unit8.imass["Bacteria"] = results_bacteria["bacteria"]*1000/24
    unit8.imass["Water"] = results_bacteria["water"]*1000/24

    unit9.tau = row["units.fermentation.HRT"]
    
    #split = row["units.fermentation.split_recycle_fraction"]
    #split_vector = [split, 1 - split]
    #unit10.split = split_vector

    # System simulation
    H2_product.price = 45.0
    system.simulate()

    # TEA 
    # TEA parameter settings

    tea = BiohydrogenTEA(system=sys,
                     IRR=0.15,
                     duration=(2018, 2038),
                     depreciation='MACRS7',
                     income_tax=0.21, # Previously 35% in published study
                     operating_days=330,
                     lang_factor=3,
                     construction_schedule=(0.4, 0.6),
                     WC_over_FCI=0.05,
                     labor_cost=2.5e6,
                     fringe_benefits=0.4,
                     property_tax=0.001,
                     property_insurance=0.005,
                     supplies=0.20,
                     maintenance=0.01,
                     administration=0.005)
    #tea.system = system
    npv_value = tea.NPV

    return npv_value
