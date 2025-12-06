22#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Nov 30 13:18:04 2025

@author: facu
"""

import numpy as np
import scipy.signal as sig
import matplotlib.pyplot as plt

# %%FUNCION PAR3 CALCULAR VALORES DE RESISTENCIAS
def calculo_param(den=[1.,np.sqrt(2),1.],W0=np.pi*2*1e3,ATT=3,C1=1e-9,C2=1e-9,AV=1, R3=1e3):
    #Por defecto se consideR3n Capacitores de 1n,  R3 = 1k
    #Ganancia AV 1 y F0 = 1kHz
    #Denominador butter normalizado   
    
    #CALCULO DE CONSTANTES DE NORMALIZACION (se calcula en función del valor del capacitor)
    om_w = W0
    om_z = 1/(C1*om_w) 
    
    if(ATT!=3):
        eps = np.sqrt(np.power(10,ATT/10)-1)
        om_wb = 1/np.power(eps,1/2)
        om_w = om_w * om_wb
    
    #CALCULO DE COMPONENTES
    
    c1_n = C1 *om_w*om_z #Deberia dar 1
    
    #Si la ganancia es 1, desestimo R3 y RB
    if(AV==1):
        R3_n=0
        rb_n=0    
        c2_n = C2* om_w * om_z
        c_q = -1
        
        
    else:
        R3_n = R3/om_z
        rb_n = (AV - 1)*R3_n
        c2_n = c1_n
        c_q = -1 + (R3_n/rb_n)
        
    
    a_q = -den[2]*c1_n*c2_n
    b_q = den[1]*c1_n
    
    
    if(b_q*b_q < 4*a_q*c_q):
        print("No se puede")
        return {"NO  SE PUEDE":-1}
    r2_n1 = (-1*b_q + np.sqrt(b_q*b_q - (4*a_q*c_q)) )/(2*a_q)
    r2_n2 = (-1*b_q - np.sqrt(b_q*b_q - (4*a_q*c_q)) )/(2*a_q)

    if(r2_n1<=0):
        r2_n = r2_n2
    else:
        r2_n = r2_n1

    #Despejando un sistema de ecuaciones, se llega a las siguientes expresiones.
    r1_n = 1/den[2]/r2_n/c1_n/c2_n    
    
    #Desnormalizo valores según om_2 y om_z 
    R1 = r1_n * om_z
    R2 = r2_n * om_z
    C1 = c1_n /om_z /om_w
    C2 = c2_n /om_z /om_w
    RB = rb_n * om_z
    R3 = R3_n * om_z
    
    
    return {"R1":R1,"R2":R2,"R3":R3,"R4":RB,"C1":C1,"C2":C2}
    # return {"R1":r1_n,"R2":r2_n,"R3":R3_n,"RB":rb_n,"C1":c1_n,"C2":c2_n}
   

# %% PRIMER FILTRO: ANTIALIASING CON GANANCIA EN BANDA DE PASO

#Para tener -1dB en una frecuencia de paso, se puede calcular con butter haciendo la siguiente tR3nsformacion
W0 = 2*np.pi*20e3 #W0 escalada según w_butter para lograr que en esa frecuencia haya -1dB en lugar de -3dB

#Parámetros de diseño fijos
C = 6.8e-9
R3 = 1e3
AV = 2

comp = calculo_param(C1=C, C2=C, R3=R3, AV=AV, W0=W0, ATT=1)

for n,m in comp.items():
    print(f"{n}={m:.3e}")
"R1 590, R2 1.18K"
# %% SEGUNDO FILTRO: ANTIALISING SIN GANANCIA EN BANDA DE PASO
#Para tener -1dB en una frecuencia de paso, se puede calcular con butter haciendo la siguiente tR3nsformacion
 
den = [1.,np.sqrt(2),1.]
W0 = 2*np.pi*20e3 #W0 escalada según w_butter para lograr que en esa frecuencia haya -1dB en lugar de -3dB

#Parámetros de diseño fijos
C1 = 10e-9
C2 = 1.3e-9
R3 = 1e3
AV = 1

comp = calculo_param(C1=C1, C2=C2, R3=R3, AV=AV, W0=W0, ATT = 1)

for n,m in comp.items():
    print(f"{n}={m:.3e}")
"R1 5.76K, R2 430"

# %% TERCER FILTRO: SIN GANANCIA, FC=1kHz

den = [1.,np.sqrt(2),1.]
W0 = 2*np.pi*1e3

#Parámetros de diseño fijos
C1 = 10e-9
C2 = 4.7e-9
R3 = 1e3
AV = 1

comp = calculo_param(C1=C1, C2=C2, R3=R3, AV=AV, W0=W0)

for n,m in comp.items():
    print(f"{n}={m:.3e}")
"R1 29.8K, R2 18K"

# %% CUARTO FILTRO: SIN GANANCIA, FC=100kHz


den = [1.,np.sqrt(2),1.]
W0 = 2*np.pi*100e3

#Parámetros de diseño fijos
C1 = 1e-9
C2 = 470e-12
AV = 1

comp = calculo_param(C1=C1, C2=C2, R3=R3, AV=AV, W0=W0)

for n,m in comp.items():
    print(f"{n}={m:.3e}")

"R1 3K, R2 1.8K"




