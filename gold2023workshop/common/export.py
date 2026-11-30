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
    if formula == 'H2O@':
        return 'H2O'
    result = formula.find('@')
    if result!=-1:
        return formula.replace("@", "")
    return formula

def to_reactant(y, x, first=False):
    if y > 0.0:
        if first:
            return f' {round(y, 4)}{to_phreeqc_formula(x)}'
        else:
            return f' +{round(y, 4)}{to_phreeqc_formula(x)}'
    else:
        return f' {round(y, 4)}{to_phreeqc_formula(x)}'

def phreeqc_reaction_equation(formula, reaction_dic):
    reaction_keys = list(reaction_dic.keys())
    equation = f''+ formula + ' ='
    
    for x, y in reaction_dic.items():
        if x == reaction_keys[0]:
            equation = equation + to_reactant(y,x, True)
        else:
            if x != reaction_keys[-1]:
                equation = equation + to_reactant(y,x, False)
    
    return equation

def reaction_to_phreeqc(substance, reaction, props):
    
    reaction_eq = phreeqc_reaction_equation(substance.formula(), reaction)
    
    return (f"{substance.symbol()}\n"
                         f"\t{reaction_eq}\n"
                         f"\t-Vm {substance.thermoReferenceProperties().volume.val:.2f}\n"
                         f"\t-analytical_expression {props['A1']:.6f} {props['A2']:.6f} {props['A3']:.6f} {props['A4']:.6f} {props['A5']:.6f} {props['A6']:.6f}\n"
                         f"\t-log_K {props['logK']:.4f}\n"
                         f"\n")
                         
def func(x, a1, a2, a3, a4, a5, a6):
    x = x+273.15
    return a1+a2*x+a3/x+a4*np.log10(x)+a5/(x*x)+a6*(x*x)

def to_phreeqc(filename, engine, substances, reactions, reactions_dic, analytical=True):
    string_ = f''
    R_= 8.3144621
    # each reaction belongs to the substance that it forms, not to the substance at the same position in the list
    by_symbol = {s.symbol(): s for s in substances}
    formed = [[key for key in dic if key in by_symbol] for dic in reactions_dic]
    if len(reactions) != len(reactions_dic) or any(len(keys) != 1 for keys in formed) \
            or sorted(keys[0] for keys in formed) != sorted(by_symbol):
        raise ValueError(f'need one reaction for each substance; the reactions form {formed}, the substances are {list(by_symbol)}')
    for i, r in enumerate(reactions):
        props = engine.thermoPropertiesReaction(298.15, 0, r)
        logkr = props.log_equilibrium_constant.val
        Gr = props.reaction_gibbs_energy.val
        Sr = props.reaction_entropy.val
        Cpr = props.reaction_heat_capacity_cp.val
        Hr = Gr+298.15*Sr
        A1 = (Sr-Cpr*(1+np.log(298.15)))/(R_*np.log(10))
        A2 = 0.0
        A3 = (Cpr*298.15-Hr)/(R_*np.log(10))
        A4 = Cpr/R_
        A5 = 0.0
        A6 = 0.0
        
        if analytical:
            initial_params = [A1,A2,A3,A4,A5,A6]
            xdata = list(range(0, 300, 5))
            ydata = [engine.thermoPropertiesReaction(t+273.1501, 0, r).log_equilibrium_constant.val for t in xdata]
            popt, pcov = curve_fit(func, xdata, ydata, initial_params)
            #print(popt)
            A1 = popt[0]
            A2 = popt[1]
            A3 = popt[2]
            A4 = popt[3]
            A5 = popt[4]
            A6 = popt[5]
        
        string_ = string_+reaction_to_phreeqc(by_symbol[formed[i][0]], reactions_dic[i],{'A1':A1, 'A2':A2, 'A3':A3, 'A4':A4, 'A5':A5,'A6':A6, 'logK':logkr})
    #open text file
    text_file = open(filename, "w")
 
    #write string to file
    text_file.write(string_)
 
    #close file
    text_file.close()  
