import numpy as np 
import math
R = 8.314
def Vm(T, P, Tc, Pc, omega) :
    ac = (0.45724 * R**2 * Tc**2) / Pc
    b = 0.07780 * (R * Tc) / Pc
    Tr = T / Tc
    k = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    alpha = (1 + k * (1 - math.sqrt(Tr)))**2
    a = ac * alpha 
    A = P
    B = P * b - R * T
    C = a - 3 * P * b**2 - 2 * R * T * b
    D = P * b**3 + R * T * b**2 - a * b
    z=[A,B,C,D]
    s=np.roots(z)  # s presente tous les racines 

    Vm_list = []
    for r in s:
       
        if abs(r.imag) < 1e-6 and r.real > b:      
            Vm_list.append(float(r.real)) 

    return sorted(Vm_list, reverse=True) 

# Exemple d'apllication pour Amoniac NH3 :
T = 313       # k
P = 7e+5      #Pa
Tc = 405.4    
Pc = 1.1353e+07  
omega = 0.256

volumes_molaire = Vm(T, P, Tc, Pc, omega)

if len(volumes_molaire) == 3:
    print(f"Phase Vapeur : {volumes_molaire[0]:.6e} m3/mol")         # On prend 6 Valeurs aprés la vergule
    print(f"Phase Liquide  : {volumes_molaire[2]:.6e} m3/mol")       # La valeur de volumes[1] n'a pas de sens physique stable
elif len(volumes_molaire) == 1:
    print(f"Volume molaire pour une seule phase : {volumes_molaire[0]:.6e} m3/mol")

