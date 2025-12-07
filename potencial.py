#importando los encabezados
#from cProfile import label
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import axes3d
from matplotlib import style
from pylab import *
# Configura Matplotlib para usar LaTeX para todo el texto
plt.rcParams.update({
    "text.usetex": True,           # Habilita el uso de LaTeX
    "font.family": "serif",        # Usa una familia de fuentes serif
    "font.serif": ["Computer Modern Roman"], # Especifica la fuente de LaTeX
})
#DEfinición de constantes
G=1
M=1
L=5
a=1
E=1
#Potencial newtoniano
def V1(r,L,G,M):
    return ((L**2)/(2*(r**2)))-((G*M)/r)
#Potencial relativista de Schwarzschild
def V2(r,L,G,M):
    #return (1-((2*G*M)/r))*(1+((L**2)/(r**2)))
    return -(1/r)+((L**2)/(2*r**2))-((L**2)/(r**3))
#Potencial relativista de Kerr
#forma No 1
def V3 (r,L,M,a,E):
    Delta = (r**2) + (a**2) - (2*M*r)
    Sigma = (r**2)
    Gtt = -(1-((2*M*r)/(Sigma)))
    Gtp = -(2*M*r*a)/Sigma
    Grr = Sigma/Delta
    Gpp = (r**2) + (a**2) + ((2*M*r*(a**2))/Sigma)
    return (1/Grr)*(1-( ((Gpp*(E**2))+(2*Gtp*E*L)+(Gtt*(L**2))) / Delta))

#Ebergía máxima y mínima del potencial relativista de Kerr
def Energi(E, L, a, M):
    """
    Encuentra el radio del mínimo del potencial de Kerr.
    Resuelve dV₃/dr = 0 analíticamente.
    """
    term1 = a**2 * (1 - E**2) + L**2
    term2 = (a*E - L)**2
    discriminante = term1**2 - 12 * M**2 * term2
    
    if discriminante < 0:
        return np.nan
    
    r_min = (term1 + np.sqrt(discriminante)) / (2*M)
    return r_min

#definiendo los valores de r
rs=np.linspace(0.00000001,1000,1000000)
rn=np.linspace(0,10,100000)
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#POTENCIAL NEWTONIANO
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#definiendo el tamaño de la grafica
plt.style.use('ggplot')
plt.figure(figsize=(10,7))
plt.title('Potencial Efectivo Newtoniano 'r'$V_{eff}(r)$')
plt.xlabel(r'$r$')
plt.ylabel(r'$V_{eff}(r)$')
plt.axhline(1, label='1',color='peru')
plt.grid(visible=True, which='major', color=(0,0,0), linestyle='-')
plt.minorticks_on()
plt.grid(visible=True, which='minor', color=(0.2,0.2,0.2), linestyle='-', alpha=0.2)
plt.minorticks_on()
plt.xscale("log")
plt.ylim([-0.1,0.05])
plt.xlim([0,1000])
plt.axvline(0,linewidth=1, color=(1,0,0))
#plt.axhline(0,linewidth=1, color=(1,0,0))
for i in range (1,10):
    L=i
    plt.plot(rs,V1(rs,L,G,M),label=f'Con L={L}')
plt.rcParams['legend.fontsize']= 10
plt.legend(loc="upper right")
plt.savefig(f'Potencial_Newtoniano.png', dpi=400)
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#POTENCIAL DE SCHWARZSCHILD
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#definiendo el tamaño de la grafica
plt.figure(figsize=(10,7))
plt.title('Potencial efectivo de Schwarzschild ' r'$V_{eff}(r)$')
plt.xlabel(r'$r$')
plt.ylabel(r'$V(r)$')
plt.axhline(1, label='1',color='peru')
plt.grid(visible=True, which='major', color=(0,0,0), linestyle='-')
plt.minorticks_on()
plt.grid(visible=True, which='minor', color=(0.2,0.2,0.2), linestyle='-', alpha=0.2)
plt.minorticks_on()
plt.xscale("log")
plt.ylim([-0.4,1.3])
plt.xlim([0,100])
plt.axvline(0,linewidth=1, color=(1,0,0))
#plt.axhline(0,linewidth=1, color=(1,0,0))
for i in range (1,10):
    L=i
    plt.plot(rs,V2(rs,L,G,M),label=f'Con L={L}')
plt.rcParams['legend.fontsize']= 10
plt.legend(loc="upper right")
plt.savefig(f'Potencial_Relativista_Schwarzschild.png', dpi=400)

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#POTENCIAL DE KERR
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#definiendo el tamaño de la grafica
plt.figure(figsize=(10,7))
#constantes:
plt.title('Potencial efectivo de Kerr ' r'$V_{eff}(r)$' f' con a={a} y E={E}')
plt.xlabel(r'$r$')
plt.ylabel(r'$V(r)$')
plt.axhline(1, label='1',color='peru')
plt.grid(visible=True, which='major', color=(0,0,0), linestyle='-')
plt.minorticks_on()
plt.grid(visible=True, which='minor', color=(0.2,0.2,0.2), linestyle='-', alpha=0.2)
plt.minorticks_on()
plt.xscale("log")
plt.ylim([-1,4])
plt.xlim([0,100])
plt.axvline(0,linewidth=1, color=(1,0,0))
#plt.axhline(0,linewidth=1, color=(1,0,0))
for i in range (1,10):
    L=i
    plt.plot(rs,V3(rs,L,M,a,E),label=f'Con L={L}')
plt.rcParams['legend.fontsize']= 10
plt.legend(loc="upper right")
plt.savefig(f'Potencial_Relativista_kerr.png', dpi=400)

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#Comparación entre los potenciales
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
plt.figure(figsize=(10,7))
plt.title(r'$V(r)$'' Vs 'r'$r$'f' Potencial efectivo, comparación entre Schwarzschild Kerr y Newton')
plt.xlabel(' radio de la orbita 'r'$r$')
plt.ylabel(' Potencial efectivo 'r'$V(r)$')
plt.axhline(1,color='black')
plt.grid(visible=True, which='major', color=(0,0,0), linestyle='-')
plt.minorticks_on()
plt.grid(visible=True, which='minor', color=(0.2,0.2,0.2), linestyle='-', alpha=0.2)
plt.minorticks_on()
plt.xscale("log")
plt.ylim([-0.1,0.7])
plt.xlim([-1,1000])
G=1
M=1
L=5
a=1
E=1
plt.axvline(0,linewidth=1, color=(1,0,0))
plt.plot(rs,V3(rs,L,M,a,E),label='Potencial de Kerr')
plt.plot(rs,V2(rs,L,G,M),label='Potencial de Schwarzschild')
plt.plot(rs,V1(rs,L,G,M),label='Potencial de Newton')
plt.axvline(2, label='r=2GM',color='peru')
plt.axvline(L**2/G*M, label='Orbita circular newtoniana 'r'$r=$'f'{L**2/G*M}', color='red')
plt.axhline(V1(L**2/G*M,L,G,M), label='Energía de la orbita Newtoniana 'r'$E=$'f'{V1(L**2/G*M,L,G,M)}', color='yellow')
plt.axhline(V2(L**2/G*M,L,G,M), label='Energía de la orbita de Schwarzschild 'r'$E=$'f'{V2(L**2/G*M,L,G,M)}', color='orange')
plt.axhline(V3 (Energi(E,L,a,M),L,M,a,E), label='Energía de la orbita de Kerr 'r'$E=$'f'{V3 (Energi(E,L,a,M),L,M,a,E)}', color='orange')


plt.rcParams['legend.fontsize']= 10
plt.legend(loc="upper right")
plt.savefig(f'Potencial_Newtoniano_de_Schwarzschild_y_de_Kerr.png', dpi=400)
plt.show()