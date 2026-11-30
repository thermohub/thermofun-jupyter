# Copyright (C) 2022 dmiron thermoecos
# thermohub.org
# 
# This file is part of thermoexport.
# 
# thermoexport is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# 
# thermoexport is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License
# along with thermoexport.  If not, see <http://www.gnu.org/licenses/>.

import re
import thermofun as fun
import traceback
import numpy as np
from scipy.optimize import curve_fit

def _chess_aq_formulas(formula):
    """Converts a GEMS formula to CHESS format 

    Args:
        formula (string): chemical formula GEMS format

    Returns:
        string: CHESS formula
    """
    if formula == 'H2O@':
        return 'H2O'
    result = formula.find('@')
    if result!=-1:
        return formula.replace("@", "(aq)")

    word_list = re.split(r"-", formula)
    if len(word_list)==2:
        return f'{word_list[0]}[{word_list[1]}-]'
    else:
        word_list = re.split(r"\+", formula)
        if len(word_list)==2:
            return f'{word_list[0]}[{word_list[1]}+]'
        else:
            return formula

def to_chess(filename, substances, reactions, Ts, logKs, datasource):
    string_ = f''
    for i, s in enumerate(substances):
        #print(s, reactions[i], Ts, logKs[i])
        string_ = string_+reaction_to_chess(s, reactions[i], Ts, logKs[i], datasource)
    #open text file
    text_file = open(filename, "w")
 
    #write string to file
    text_file.write(string_)
 
    #close file
    text_file.close()   

def reaction_to_chess(substance, reaction, Ts, logKs, datasource):
    """Generates a string in CHESS format for a substance with given reaction and data

    Args:
        substance (thermofun::substance): substance object containing data for substance
        reaction (dic): reaction, reactants and their coefficients
        Ts (list): list of temperatures
        logKs (list): list of logKs, should be [0,25,60,100,150,200,250,300]
        datasource (string): source of data

    Returns:
        string: reaction in chess format to be written to txt file
    """
    
    if len(logKs)!=8:
        raise Exception(f"For Chess export the logK list needs to have a size of 8")
        
    TChess = [0,25,60,100,150,200,250,300]
    Ts.sort()
    if Ts!=TChess:
        raise Exception(f"Temperature list is not according to Chess format {TChess}")
    
    try:
        # fix hydrated Si
        coeff_h2o=0
        coeff_siO2=0
        for x, y in reaction.items():
            if x == 'H2O@':
                coeff_h2o=y
            if x == 'SiO2@':
                coeff_siO2=y
        
        coeff_h2o = coeff_h2o-2*coeff_siO2

        string_composition = f""
        last_key = list(reaction)[-2]
        for x, y in reaction.items():
            if x!=substance.symbol():
                if x == 'H2O@':
                    y=coeff_h2o
                if x == 'SiO2@':
                    x='H4SiO4'

                if x == last_key:
                    string_composition = string_composition + f" {round(y, 4)} {_chess_aq_formulas(x)}"
                else:
                    string_composition = string_composition + f" {round(y, 4)} {_chess_aq_formulas(x)},"
    
        return (f"  {substance.symbol()} {{\n"
                         f"    vol.weight = {100*substance.molarMass()/(substance.thermoReferenceProperties().volume.val):.2f} kg/m3\n"
                         f"    composition ={string_composition}\n"
                         f"    logK = {logKs[0]:.3f}(0), {logKs[1]:.3f}(25), {logKs[2]:.3f}(60), {logKs[3]:.3f}(100), \\\n"
                         f"           {logKs[4]:.3f}(150), {logKs[5]:.3f}(200), {logKs[6]:.3f}(250), {logKs[7]:.3f}(300)\n"
                         f"    comment {{\n"
                         f"      Ref vol.weight : {datasource}\n"
                         f"    }}\n"
                         f"  }}\n")

    except:
        print("An error occurred") 
        traceback.print_exc()

def to_phreeqc_formula(formula):
    """A formula or species name as PHREEQC reads it."""
    if formula == 'H2O@':
        return 'H2O'
    formula = re.sub(r"\|-?\d+\|", "", formula)              # valence marks, as in Fe|3|
    return formula.replace("[", "(").replace("]", ")").replace("@", "")   # PHREEQC keeps [ ] for isotope names

def phreeqc_reaction_equation(substance, key, reaction):
    """The PHASES equation of PHREEQC is the dissolution of the phase: formula = species.

    reaction is the formation reaction {species: coefficient}, where key is the substance, with coefficient 1, so the
    coefficients of the other species change sign.
    """
    if abs(reaction[key] - 1.0) > 1e-12:
        raise ValueError(f'the coefficient of {key} in its formation reaction must be 1: {reaction}')
    species = {name: -coeff for name, coeff in reaction.items() if name != key}

    equation = f'{to_phreeqc_formula(substance.formula())} ='
    first = True
    for name, coeff in sorted(species.items(), key=lambda item: item[1] < 0):  # positive terms first
        value = round(abs(coeff), 4)
        if value == 0:
            continue
        sign = '-' if coeff < 0 else ('' if first else '+')
        number = '' if value == 1 else f'{value:g}'
        equation += f' {sign} {number}{to_phreeqc_formula(name)}' if sign else f' {number}{to_phreeqc_formula(name)}'
        first = False
    return equation

def reaction_to_phreeqc(engine, substance, key, reaction, props):
    # molar volume of the phase at 25 degC and 1 bar in cm3/mol, as PHREEQC reads it: ThermoFun 2 gives m3/mol, 0.x J/bar
    to_cm3 = 1e6 if getattr(fun, 'volume_unit', None) == 'm3/mol' else 10.0
    volume = engine.thermoPropertiesSubstance(298.15, 1e5, key).volume.val*to_cm3
    analytic = ' '.join(f'{value:.10e}' for value in props['A'])
    return (f"{substance.symbol()}\n"
            f"\t{phreeqc_reaction_equation(substance, key, reaction)}\n"
            f"\t-Vm {volume:.2f}\n"
            f"\t-analytical_expression {analytic}\n"
            f"\t-log_k {props['logK']:.4f}\n"
            f"\n")

def func(x, a1, a2, a3, a4, a5, a6):
    x = x+273.15
    return a1+a2*x+a3/x+a4*np.log10(x)+a5/(x*x)+a6*(x*x)

def to_phreeqc(filename, engine, substances, reactions, reactions_dic, analytical=True):
    """Write a PHASES block for the substances, from their formation reactions."""
    # each reaction belongs to the substance that it forms, not to the substance at the same position in the list; the
    # reaction names its species by symbol, or by formula where the symbols of the substances were changed afterwards
    by_name = {name: s for s in substances for name in (s.formula(), s.symbol())}
    formed = [[key for key in dic if key in by_name] for dic in reactions_dic]
    if len(reactions) != len(reactions_dic) or any(len(keys) != 1 for keys in formed) \
            or sorted(by_name[keys[0]].symbol() for keys in formed) != sorted(s.symbol() for s in substances):
        raise ValueError(f'need one reaction for each substance; the reactions form {formed}, '
                         f'the substances are {[s.symbol() for s in substances]}')
    string_ = 'PHASES\n'
    R_= 8.3144621
    for i, r in enumerate(reactions):
        props = engine.thermoPropertiesReaction(298.15, 0, r)
        logkr = props.log_equilibrium_constant.val
        Gr = props.reaction_gibbs_energy.val
        Sr = props.reaction_entropy.val
        Cpr = props.reaction_heat_capacity_cp.val
        Hr = Gr+298.15*Sr
        # log10 K = A1 + A2 T + A3/T + A4 log10 T + A5/T^2 + A6 T^2 of the formation reaction
        A = [(Sr-Cpr*(1+np.log(298.15)))/(R_*np.log(10)), 0.0, (Cpr*298.15-Hr)/(R_*np.log(10)), Cpr/R_, 0.0, 0.0]
        if analytical:
            xdata = np.arange(0, 300, 5)
            ydata = [engine.thermoPropertiesReaction(t+273.1501, 0, r).log_equilibrium_constant.val for t in xdata]
            A, _ = curve_fit(func, xdata, ydata, A)
        # PHREEQC wants the dissolution reaction: log K and its coefficients change sign
        string_ = string_+reaction_to_phreeqc(engine, by_name[formed[i][0]], formed[i][0], reactions_dic[i],
                                              {'A': [-a for a in A], 'logK': -logkr})
    with open(filename, "w") as text_file:
        text_file.write(string_)
