#region Comm
# Near-Field to Far-Field Transformation for Antenna Measurements (NF2FF)
# J. Logan (john_logan@mail.uri.edu)
# A. P. Mynster (andersmynster@hotmail.com)
# M. J. Pelk (m.j.pelk@tudelft.nl)
# C. Ponder (chris.ponder@sli-institute.ac.uk)
# K. Van Caekenberghe (vcaeken@umich.edu) 
# 
# Bug fixes:
# 1. Aspect ratio maintained during zero padding
#
# New extensions include:
# 1. Holographic back projection. Hologram analysis can also be used to study near field communication (NFC) antennas. 
# 2. Cross polarization (Ludwig 1 and 3)
# 3. Probe compensation (EXPERIMENTAL)
#
# The script assumes:
# 1. Rectangular coordinate system with z axis normal to planar aperture
# 2. exp(j*omega*t) time dependence convention. Please, substitute i with -j
#    whenever implementing exp(-i*omega*t) time dependence convention based
#    algorithms.
#
# The script uses:
# 1. Near field datasets of a 94 GHz slotted waveguide (U.S. Patent No.: 7,994,969)
#    can be downloaded from: http://www-personal.umich.edu/~vcaeken/DATASETS.zip.
# 2. GoldsteinUnwrap2D.m, posted on the fileexchangewebsite by B. Spottiswoode on 
#    22 December 2008
# 3. Sphere3D.m, posted on the fileexchange website by J. M. De Freitas on 
#    15 September 2005
# 
# Sought-after extensions are listed below. Please post them on the 
# website, if you are willing to contribute:
# 1. Cylindrical and spherical near field to far field transformation
# 2. Graphical user interface
#
# References:
# 1. C. A. Balanis, "Antenna Theory, Analysis and Design, 2nd Ed.", Wiley, 1997. [exp(j*omega*t) time dependence convention]
# 2. D. Paris, W. Leach, Jr., E. Joy, "Basic Theory of Probe-Compensated Near-Field Measurements", IEEE Transactions on Antennas and Propagation, Vol. 26, No. 3, May 1978. [exp(-i*omega*t) time dependence convention]
# 3. A. D. Yaghjian, "Approximate Formulas for the Far Field and Gain of Open-Ended Rectangular Waveguide", IEEE Transactions on Antennas and Propagation, Vol. 32, No. 4, April 1984. [exp(-i*omega*t) time dependence convention]
# 4. A. D. Yaghjian, "An Overview of Near-Field Antenna Measurements", IEEE Transactions on Antennas and Propagation, Vol. 34, No. 1, June 1986. [exp(-i*omega*t) time dependence convention]
# 5. G. F. Masters, "Probe-Correction Coefficients Derived From Near-Field Measurements", AMTA Conference, October 7-11, 1991.
# 6. J. J. Lee, E. M. Ferren, D. P. Woollen, and K. M. Lee, "Near-Field Probe Used as a Diagnostic Tool to Locate Defective Elements in an Array Antenna", IEEE Transactions on Antennas and Propagation, Vol. 36, No. 6, June 1988. [exp(-i*omega*t) time dependence convention]
# 7. http://www.fftw.org/
# 8. R. M. Goldstein, H. A. Zebken, and C. L. Werner, "Satellite Radar Interferometry: Two-Dimensional Phase Unwrapping", Radio Sci., Vol. 23, No. 4, pp. 713-720, 1988.
# 9. D. C. Ghiglia and M. D. Pritt, "Two-Dimensional Phase Unwrapping: Theory, Algorithms and Software". Wiley-Interscience, 1998.
# 10. J. M. De Freitas. "SPHERE3D: A Matlab Function to Plot 3-Dimensional Data on a Spherical Surface".
#    QinetiQ Ltd, Winfrith Technology Centre, Winfrith,
#    Dorchester DT2 8XJ. UK. 15 September 2005.
#endregion

# See Balandis, ed.3 pg.974,1019 (17.5)--(17.13)

# Page 1019, The procedure then to determine the far-zone field from near-field measurements is
# as follows:
# 1. Measure the electric field components Exa(x', y', z'= 0 and for y in the near field.
# 2. Find the plane wave spectrum functions fx and fy using (17-7a) and (17-7b).
# 3. Determine the far-zone electric field using (17-8) or (17-9a) and (17-9b).

from math import floor
import tkinter as tk
import scipy.io as sciIO
import numpy as np    
from scipy.sparse.linalg import eigs 
import matplotlib.pyplot as plt
import scipy.fftpack as sfft
from matplotlib import cm
from scipy import interpolate
from scipy.interpolate import interpn, griddata
import scipy.fft
from ArchFDTD_17c import ColorPrintG, ColorPrintY, ColorPrintR, ColorPrintC, ColorPrintM, Plot3D, Plot3D_1,ChangeFileName
import os

SMALL_SIZE = 7 #8
MEDIUM_SIZE = 10
BIGGER_SIZE = 12
elev, azim = 25, -130
pi = np.pi
c = 299792458

# - - - - - - - - - - - - - - - - - - -
def CreateDictOfData(sdata1):    
    keys1 =['fstart', 'fstop', 'fpoints', 'freq', 'x_step', 'y_step', 'xpoints', 'ypoints' \
            , 'xpos_rel', 'ypos_rel', 's11', 's12', 's21', 's22']
    nums=[]
    for i in range(len(keys1)):
            nums.append(sdata1[0,0][i])

    dictOfAll1 = {keys1[i]: nums[i] for i in range(len(nums))}    

    return dictOfAll1  
# - - - - - - - - - - - - - - - - - - -
def GetVarFromMatFile(varMlab, mat_fname ):    
    mat_contents = sciIO.loadmat(mat_fname)
    
    
        #nestedList1 =[["Meena", 30, ["Lucknow", "UP"]], ["Arun", 40, ["Rampur", "UP"]], ["Hina", 35, ["Rohini", "Delhi"]],["Aman", 45, ["Govindpuri", "Delhi"]]]
    nestedList1 = mat_contents[varMlab] 
        # print("Printing the nested array: ")
        # print("\n", nestedList1, "\n")
        # print("Printing the information fetched from the nested array: \n")
        # for item in nestedList1:
        #     print(item[0], "is", item[1],"years old", "and lives in", item[2][0], ",",item[2][1]) 
    if 1:    
        print(varMlab)
        for list1 in nestedList1:
            #print("\nPrinting the person's record fetched from the nested array: \n")
            for l in list1:
                print(l.dtype)
                #print(l.real)
                # isitalist=isinstance(l, list)
                # if (isitalist==True):
                #     for x in range(0, len(l)):
                #         print(l[x])
                # else:
                #     print(l) 
        
    return mat_contents[varMlab]    
#  - - - - - - - - - - - - - - - - - - -
class Cl_NearFar():

    #def __init__(self, paramsToCalc, paramsFigsShow) -> None:
    def InitParams(self, paramField = None, paramsFigsShow = None, paramsFigsSave=None, saveMLab=0, infoNF = "InfoNF"):
    
        ColorPrintG("Cl_NearFar --> InitParams. Please wait...")

        self._isSaveMLab = saveMLab
        self._InfoNF = infoNF
        self.Etheta, self.Ephi, self.W = [], [], []

        #s1 = f"wp={self._drudeOmegaP:.2E}tF={self._tFin}di={self._diamExt}wi={self._width}"

        # s2 = f"sd={self._seed}ind={self._indRefr}lf={self._laserFact}wa={self._omegaA}shf={spaceShift}NSocs={self._NSoc}cyl={self._numCylsInX}"
        #self._fNameClass = s1 + s2
        self._fNameClass = "Cl_NearFar_"+infoNF
        
        [fld2D_1,fld2D_2] = paramField        
        #Ez = np.array(Ez)

        fMatName1 = "scanarray_pol1_h6mm-10_2_2009.mat"                
        sdata1 = GetVarFromMatFile("sdata", fMatName1)            
        dictOfAll1 = CreateDictOfData(sdata1)    
        
        fMatName2 = "scanarray_pol2_h6mm-10_2_2009.mat"            
        sdata2 = GetVarFromMatFile("sdata", fMatName2)            
        dictOfAll2 = CreateDictOfData(sdata2)   
                
        freq = dictOfAll1['freq']
        N = len(freq.T)
        freq = freq.reshape(N)
        f_start = dictOfAll1['fstart'] #freq[1-1]
        f_stop = dictOfAll1['fstop'] #freq[N-1]
        
        df = (f_stop - f_start)/(N - 1)
        dt = 1/(N*df)

        t = np.arange(0,N-1+1)*dt;   
        t = t.reshape(N) 
        x = c* t; 
        
        ypoints = dictOfAll1['ypoints']
        xpoints = dictOfAll1['xpoints']    

        xpoints = fld2D_1.shape[0]
        ypoints = fld2D_1.shape[1]

        IndInit = 200-0
        IndFinal = 200+1
        isDebug = True
        #isDebug = False   

        # if isDebug == True:
        #     freq = np.arange(1.,N+1,1)
        #     freq *= 1e9

        #isLog10 = True
        isLog10 = False

        #paramsToCalc 
        [self.dictOfAll1, self.dictOfAll2, self.freq, self.f_start, self.f_stop, self.t, self.x, self.xpoints, self.ypoints \
                    , self.IndInit, self.IndFinal, self.isDebug, self.isLog10, self.fld2D_1, self.fld2D_2] \
            = [dictOfAll1, dictOfAll2, freq, f_start, f_stop, t, x, xpoints, ypoints \
                    , IndInit, IndFinal, isDebug, isLog10, fld2D_1, fld2D_2]
    
        [self.isShowFig1,self.isShowFig2,self.isShowFig3,self.isShowFig4,self.isShowFig5 \
            ,self.isShowFig6,self.isShowFig7,self.isShowFig8,self.isShowFig9] = paramsFigsShow
        
        [self.isSaveFig1,self.isSaveFig2,self.isSaveFig3,self.isSaveFig4,self.isSaveFig5 \
            ,self.isSaveFig6,self.isSaveFig7,self.isSaveFig8,self.isSaveFig9] = paramsFigsSave
        
        self.smallNmb = 1e-4
        #isLog10 = True
        # isLog10 = False
        # self.isLog10 = isLog10

        nt=len(self.t)
        self.nt = nt
        self.nt = 1
        print(f"smallNmb={self.smallNmb}")
        #self.field2dData = dictOfAll1['s21']; 
        # isDebug = True
        #isDebug = False
        #self.freq = self.freq.reshape(nt)
        ColorPrintC(f"{isDebug=}, {isLog10=}")

        if isDebug == True:

            ColorPrintG("Photonics:")
            #self.xpoints, self.ypoints = 98,98
            nx, ny = int(self.xpoints), int(self.ypoints)
            
            tp3 = np.dtype([('vectT', 'c16', nt)])
            my_strucArr3_1 = np.zeros((nx,ny), dtype=tp3) 
            my_strucArr3_2 = np.zeros((nx,ny), dtype=tp3) 
            #kk = 1e-12
            #kk = 2e3
            kk = 3e-1
            # kk = 2e1
            
            ColorPrintR(f"{kk=}")
            kkx, kky = kk,kk
            ff0 = self.freq
            
            def testfunc3a(i1,i2, nt):                
                nodeXyTime1 = np.zeros((nt), dtype=complex)  
                nodeXyTime2 = np.zeros((nt), dtype=complex)  
                for tt in range(nt):
                    ff = ff0[tt]
                    ff *= 1.0e-9
                    #nodeXyTime[tt] = np.exp( -1j*kkx*i1 -1j*kky*i2 +1j*ff*tt)
                    #nodeXyTime[tt] = np.sin( kkx*i1 +kky*i2)*np.exp(1j*ff*tt)
                    nodeXyTime1[tt] = self.fld2D_1[i1,i2]
                    nodeXyTime2[tt] = self.fld2D_2[i1,i2]
                    #nodeXyTime[tt] *= 1e6
                
                return nodeXyTime1, nodeXyTime2
            
            print("Prepare init data...")
            for i in range(nx):
                print(f"{i=}", end="\r")
                for j in range(ny):
                    
                    tmp1, tmp2 = testfunc3a(i,j, nt)
                    my_strucArr3_1['vectT'][i,j] = tmp1
                    my_strucArr3_2['vectT'][i,j] = tmp2

            #tmp = my_strucArr3[0,0]['vectT'][1]
            self.field2dData1 = my_strucArr3_1
            self.field2dData2 = my_strucArr3_2

        else:
            self.field2dData1 = dictOfAll1['s21']
            self.field2dData2 = dictOfAll2['s21']
                 
        print("\nInit done.\nStart Near-Far calculation. Please wait...")   

        # self.MainCalc() 
# - - - - - - - - - PlotFig1- - - - - - - - - - - - - - -
    def PlotFig1(self, info1="Fig", info2=None): 
        print(f"{info1}")   
        xpoints, ypoints = self.xpoints, self.ypoints
        field2dData = self.field2dData
        
        if self.isDebug == True:
            yy = field2dData['vectT'][floor(ypoints/2)-1,floor(xpoints/2)-1]
        else: #real data
            yy = field2dData[floor(ypoints/2)-1,floor(xpoints/2)-1]
                 
        yy = yy.reshape(self.nt)        
        #yy = np.complex128(yy) # real to complex to evaluate log10   
        if self.isLog10 == True:
            yplot1 = 20*np.log10(np.abs(yy)) 
        else:
            yplot1 = 20*(np.abs(yy))    

        #211
        plt.subplot(211)
        freq = self.freq        
        plt.plot(freq/1e9,yplot1, "r-")
        plt.xlabel('Frequency (GHz)')
        plt.ylabel(r'$S_{21}$ (dB)')
        plt.grid(True)
        plt.tight_layout()
        # - - - - - - - - 212- - -        
        yplot2 = 180/pi*np.angle(yy)
        #yplot2 = yplot2.flatten()
        
        plt.subplot(212)
        plt.plot(self.freq.T/1e9,yplot2, "b")
        plt.xlabel('Frequency (GHz)')
        plt.ylabel(r'$\angle S_{21}$ (grad)')    
        if info2 != None:
            plt.suptitle(info1+". "+info2)
        #plt.suptitle("Plotting freq.domain:")
        plt.grid(True)
        plt.tight_layout()
        plt.show()  
# - - - - - - - - - PlotFig2- - - - - - - - - - - - - - -
    def PlotFig2(self, info1="Fig", info2=None):  
        print(f"{info1}")   
        xpoints, ypoints = self.xpoints, self.ypoints
        field2dData = self.field2dData
        yy = field2dData[floor(ypoints/2)-1,floor(xpoints/2)-1][20] 
        yy = np.complex128(yy) # real to complex to evaluate log10           

        #S21 in time domain        

        if self.isLog10 == True:
            yplot1 = 20*np.log10(np.complex128(np.real(np.fft.ifft(np.squeeze(yy))))) 
        else:
            yplot1 = 20*((np.real(np.fft.ifft(np.squeeze(yy))))) 

        yplot2 = yplot1     

        t, x = self.t, self.x
        plt.subplot(211)
        plt.plot(t.T*1e9,yplot1, "r-")
        plt.xlabel('Time (ns)')
        plt.ylabel(r'$S_{21}$ (dB)')
        plt.grid(True)
        plt.tight_layout()

        # - - - - - - - - Fig2b - 212- - -
        plt.subplot(212)
        plt.plot(x.T,yplot2, "b")
        plt.xlabel('Distance (m)')
        plt.ylabel(r'$S_{21}$ (dB)')    
        
        if info2 != None:
            plt.suptitle(info1+". "+info2)
        plt.grid(True)
        plt.tight_layout()
        plt.show()
# - - - - - - - - PlotFig3- - - - - - - - - - - - - - - -
    def PlotFig3(self, info1="Fig", info2=None):    
            print(f"{info1}")      
            plt.rc('font', size=MEDIUM_SIZE)          # controls default text sizes  
            # set up a figure twice as wide as it is tall
            fig = plt.figure(figsize=plt.figaspect(2),num=info1)
            #fig = plt.figure()            
            ##1-----------------
            ax = fig.add_subplot(2, 1, 1, projection='3d')            
            X, Y = np.meshgrid(self.x*1000, self.y*1000)            
            Z = self.NF_X_Magnitude
            surf = ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
        
            ax.set_xlabel('x(mm)'); ax.set_ylabel('y(mm)'); 
            ax.set_zlabel(r'$|E_{x}| (dB)$', fontsize=10, rotation=90);
            plt.title(f"f={self.f/1e9} GHz (z={self.z0*1e3}mm)")
            fig.colorbar(surf, shrink=0.5, aspect=10)
            ax.view_init(elev, azim)
            plt.tight_layout()

            #2-------------------------
            ax = fig.add_subplot(2, 1, 2, projection='3d')            
            Z = self.NF_Y_Magnitude
            surf = ax.plot_surface(X, Y, Z , rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            ax.set_xlabel('x(mm)'); ax.set_ylabel('y(mm)'); 
            ax.set_zlabel(r'$|E_{y}| (dB)$', fontsize=10, rotation=90);
            
            fig.colorbar(surf, shrink=0.5, aspect=10)
            ax.view_init(elev, azim)
            plt.tight_layout()
            if info2 != None:
                plt.suptitle(info1+". "+info2)
            
            plt.show()
# - - - - - - - - PlotFig4- - - - - - - - - - - - - - - -
    def PlotFig4(self, info1="Fig", info2=None):
            print(f"{info1}") 
        # set up a figure twice as wide as it is tall        
            #fig = plt.figure(figsize=plt.figaspect(4))
            SMALL_SIZE = 7 #8
            MEDIUM_SIZE = 10
            BIGGER_SIZE = 12
            elev, azim = 25, -130
            # fig = plt.figure(figsize = (8, 8))

            plt.rc('font', size=SMALL_SIZE)          # controls default text sizes
            #fig, axs = plt.subplots(3, 1, figsize=(3,9))
            fig = plt.figure(figsize=plt.figaspect(2),num=info1)
            X, Y = np.meshgrid(self.k_X_Rectangular,self.k_Y_Rectangular) 
            ##1--------------------
            ax = fig.add_subplot(3, 1, 1, projection='3d')            
            #surf = ax.plot_surface(X, Y,self.f_X_Rectangular_Magnitude.T);   
            Z = np.real(self.f_X_Rectangular_Magnitude.T)
            surf = ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
             
            ax.set_xlabel(r'$k_{x} (m^{-1})$'); ax.set_ylabel(r'$k_{y} (m^{-1})$'); 
            ax.set_zlabel(r'$|f_{x}| (dB)$', fontsize=10, rotation=90);
            plt.title(f"f={self.f/1e9} GHz (z={self.z0*1e3}mm)")
            fig.colorbar(surf, shrink=0.5, aspect=10)            
            ax.view_init(elev, azim)

            ##2--------------------
            ax = fig.add_subplot(3, 1, 2, projection='3d')                        
            Z = self.f_Y_Rectangular_Magnitude.T
            surf = ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            
            ax.set_xlabel(r'$k_{x} (m^{-1})$'); ax.set_ylabel(r'$k_{y} (m^{-1})$'); 
            #ax.set_zlabel(r'$|f_{y}| (dB)$', fontsize=10, rotati1on=90);
            ax.set_zlabel(r'$|f_{y}| (dB)$', fontsize=10, rotation=90);
            #ax.set_zlim(-1.01, 1.01)
            fig.colorbar(surf, shrink=0.5, aspect=10)
            ax.view_init(elev, azim)
           
            ##3-----------------------------------
            ax = fig.add_subplot(3, 1, 3, projection='3d')                        
            Z = self.f_Z_Rectangular_Magnitude.T
            surf = ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            ax.set_xlabel(r'$k_{x} (m^{-1})$'); ax.set_ylabel(r'$k_{y} (m^{-1})$'); 
            ax.set_zlabel(r'$|f_{z}| (dB)$', rotation=90);
            #ax.set_zlim(-1.01, 1.01)
            fig.colorbar(surf, shrink=0.5, aspect=10)
            ax.view_init(elev, azim)
            if info2 != None:
                    plt.suptitle(info1+". "+info2)
            plt.tight_layout()            
            plt.show()
            tmp3=1
# - - - - - - - - PlotFig5New- - - - - - - - - - - - - - - -
    def PlotFig5New(self, info1="Fig", info2=None):      
            print(f"{info1}")     
            #fig = plt.figure(figsize=plt.figaspect(2))
            # fig = plt.figure(figsize = (8, 8))

            plt.rc('font', size=SMALL_SIZE)          # controls default text sizes            
            fig = plt.figure(num=info1)             
            ## 1            
            #https://www.pythonprogramming.in/polar-contour-plot-in-matplotlib.html
            actual = np.radians(np.linspace(0, 360, 61))
            expected = np.arange(0, 360, 5.95)
                
            r, theta = np.meshgrid(expected, actual)  
            z_sph = np.cos(theta)              
                
            ax = fig.add_subplot(1, 2, 1, projection='polar')
            cntr = ax.contourf(theta, r, z_sph, cmap=cm.jet)
                   
            plt.title("*Ludwig-3 Co-Pol. Dir. [dB]")        
            fig.colorbar(cntr, shrink=0.5, aspect=10)

            ## 2            
            ax = fig.add_subplot(1, 2, 2, projection='polar') 
            cntr = ax.contourf(theta, r, z_sph, cmap=cm.jet) 
            plt.title("**Ludwig-3 Cross-Pol. Dir. [dB]")

            fig.colorbar(cntr, shrink=0.5, aspect=10)
            if info2 != None:
                    plt.suptitle(info1+". "+info2)
            plt.tight_layout() 
            plt.show()
# - - - - - - - - PlotFig5Old- - - - - - - - - - - - - - - -
    def PlotFig5(self, amp1=None, amp2=None, info1="Fig", info2=None):      
            print(f"{info1}")     
            #fig = plt.figure(figsize=plt.figaspect(2))
            # fig = plt.figure(figsize = (8, 8))

            plt.rc('font', size=SMALL_SIZE)          # controls default text sizes
            #fig, axs = plt.subplots(3, 1, figsize=(3,9))
            # fig = plt.figure(figsize=plt.figaspect(2),num=info1)    
            fig = plt.figure(num=info1)             
            ## 1
            theta, phi = self.theta, self.phi
            x_sph = np.sin(self.theta) * np.cos(phi)
            y_sph = np.sin(theta) * np.sin(phi)
            z_sph = np.cos(theta)
                        
            ax = fig.add_subplot(1, 2, 1, projection='3d')  

            #h = np.angle([0, 2 * pi], [[0, 1]])
            # delete(h)
            # hold("on")
            X, Y = np.meshgrid(x_sph, y_sph) 
            z_sph = amp1 #z_sph
            #surf = ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap=cm.jet,
            #surf = ax.plot_surface(x_sph, y_sph, z_sph, rstride=1, cstride=1, cmap=cm.jet,
                                 #linewidth=0, antialiased=False)
            # mlab surf(x_sph,y_sph,z_sph,D_Co,'EdgeAlpha',0)                                 
            surf = ax.plot_surface(x_sph, y_sph, z_sph, rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            
            #ax.pcolormesh(x_sph, y_sph, z_sph) #X,Y & data2D must all be same dimensions
            
            plt.title("*Ludwig-3 Co-Pol. Dir. [dB]")
            #caxis(M[[-30, 20]])
            fig.colorbar(surf, shrink=0.5, aspect=10)    
            ax.set_xlabel(r'$\theta (rad)$');
            ax.set_ylabel(r'$\phi (rad)$');
            # ax.set_zlabel('D_Co');  
            ax.view_init(90, -90)                   
            ax.view_init(elev, azim)                   

            ## 2
            #ax = fig.add_subplot(1, 2, 2)
            ax = fig.add_subplot(1, 2, 2, projection='3d') 
            # h = polar(M[[0, 2 * pi]], M[[0, 1]])
            # delete(h)
            # hold("on")
            # mlab surf(x_sph,y_sph,z_sph,D_Cross,'EdgeAlpha',0)
            z_sph = amp2 #z_sph
            surf = ax.plot_surface(x_sph, y_sph, z_sph, rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
             
                                   
                                   #) #, D_Cross, "EdgeAlpha", 0)
            plt.title("**Ludwig-3 Cross-Pol. Dir. [dB]")
            #caxis(M[[-30, 20]])
            fig.colorbar(surf, shrink=0.5, aspect=10)
            ax.set_xlabel(r'$\theta (rad)$');
            ax.set_ylabel(r'$\phi (rad)$');
           # ax.set_zlabel("D_Cross");  
            #ax.view_init(90, -90)
            ax.view_init(elev, azim)
            if info2 != None:
                    plt.suptitle(info1+". "+info2)
            plt.tight_layout() 
            plt.show()            
# - - - - - - - - PlotFig6- - - - - - - - - - - - - - - -
    def PlotFig6(self, info1="Fig", info2=None):  
            print(f"{info1}")  
            fig = plt.figure(figsize=plt.figaspect(3),num=info1)
            #fig = plt.figure()
            ## 1-----------------
            #ax = fig.add_subplot(3,1,1);
            theta, phi = self.theta, self.phi
            ax = fig.add_subplot(3,1,1, projection='3d')             
             
            if self.isLog10 == True:
                surf = ax.plot_surface(theta,phi,20*np.log10(np.abs(self.f_X_Spherical)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            else:
                surf = ax.plot_surface(theta,phi,20*(np.abs(self.f_X_Spherical)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            plt.title(f'***f = {self.f/1e9} GHz');
            ax.set_xlabel(r'$\theta (rad)$');
            ax.set_ylabel(r'$\phi (rad)$');
            ax.set_zlabel(r'$|f_{x}| (dB)$');
            
            fig.colorbar(surf, shrink=0.5, aspect=10) 
            ax.view_init(elev, azim)

            ## 2-----------------
            #ax = fig.add_subplot(3,1,2);
            ax = fig.add_subplot(3,1,2, projection='3d')            
            
            if self.isLog10 == True:
                surf = ax.plot_surface(theta,phi,20*np.log10(np.abs(self.f_Y_Spherical)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            else:
                surf = ax.plot_surface(theta,phi,20*(np.abs(self.f_Y_Spherical)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
             
            ax.set_xlabel(r'$\theta (rad)$');
            ax.set_ylabel(r'$\phi (rad)$');
            ax.set_zlabel(r'$|f_{y}| (dB)$');
            
            fig.colorbar(surf, shrink=0.5, aspect=10) 
            ax.view_init(elev, azim)
            ## 3-----------------
            #ax = fig.add_subplot(3,1,3);
            ax = fig.add_subplot(3,1,3, projection='3d')            
             
            if self.isLog10 == True:
                surf = ax.plot_surface(theta,phi,20*np.log10(np.abs(self.f_Z_Spherical)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
            else:
                surf = ax.plot_surface(theta,phi,20*(np.abs(self.f_Z_Spherical)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)

            ax.set_xlabel(r'$\theta (rad)$');
            ax.set_ylabel(r'$\phi (rad)$');
            ax.set_zlabel(r'$|f_{z}| (dB)$');
           
            fig.colorbar(surf, shrink=0.5, aspect=10) 
            ax.view_init(elev, azim)
            if info2 != None:
                    plt.suptitle(info1+". "+info2)
            plt.tight_layout() 
            plt.show()
# - - - - - - - PlotFig7- - - - - - - - - - - - - - - - -
    def PlotFig7(self, info1="Fig", info2=None):  
        print(f"{info1}")       
        fig = plt.figure(figsize=plt.figaspect(2),num=info1)
        theta,phi = self.theta,self.phi
        Etheta,Ephi = self.Etheta,self.Ephi 
            ## 1-----------------
            #ax = fig.add_subplot(2,1,1);
        ax = fig.add_subplot(2,1,1, projection='3d')        
        
        if self.isLog10 == True:
            surf = ax.plot_surface(theta,phi,20*np.log10(np.abs(Etheta)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
        else:
            surf = ax.plot_surface(theta,phi,20*(np.abs(Etheta)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
             
        plt.title(f'f = {self.f/1000000000} GHz')
        ax.set_xlabel(r'$\theta (rad)$');
        ax.set_ylabel(r'$\phi (rad)$');
        ax.set_zlabel(r'$|E_{\theta}| (dBi)$');

            
        fig.colorbar(surf, shrink=0.5, aspect=10) 
        ax.view_init(elev, azim)
            ## 2-----------------
            #ax = fig.add_subplot(2,1,2);
        ax = fig.add_subplot(2,1,2, projection='3d')
        
        
        if self.isLog10 == True:
            surf = ax.plot_surface(theta,phi,20*np.log10(np.abs(Ephi)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
        else:
            surf = ax.plot_surface(theta,phi,20*(np.abs(Ephi)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
             
        ax.set_xlabel(r'$\theta (rad)$');
        ax.set_ylabel(r'$\phi (rad)$');
        ax.set_zlabel(r'$|E_{\phi}| (dBi)$');
        
        fig.colorbar(surf, shrink=0.5, aspect=10) 
        ax.view_init(elev, azim)
        if info2 != None:
                    plt.suptitle(info1+". "+info2)
        plt.tight_layout() 
        plt.show()
# - - - - - - - - PlotFig8_XY- - - - - - - - - - - - - - - -
    def PlotFig8_XY(self, info1="Fig", info2=None):  
        print(f"Entering PlotFig8_XY, {info1}. Please wait...")

        theta, phi = self.theta[1,:], self.phi[:,1]
        pointsSphAll = (phi, theta)
        #pointsSphAll = (theta, phi)
        n10 = len(phi)

        nn=n10
        xPlane, yPlane = np.zeros(nn), np.zeros(nn) #interp. to plane coord.
        tt, pp = np.zeros(nn), np.zeros(nn) #interp. from spher coord.
        dataSpher = np.zeros((nn,nn))
        dataPlane = np.zeros((nn,nn))
        
        #self.W = np.array(self.W)
        phi = np.array(phi)
        theta = np.array(theta)
        print("Fill arrays to make interpolation. Please wait...")
        for i in range(nn):
            for j in range(nn):
                phi1, theta1 = phi[i], theta[j] # get a sph.point
                pp[i], tt[j] = phi1, theta1 

                #dataSpher[i,j] = self.W[i,j] #funToInterp_2D(theta1, phi1) 
                dataSpher[i,j] = self.W[j,i] #funToInterp_2D(theta1, phi1) 

                if 0:
                    #    Evaluate the interpolating function at a point
                    pointNew = np.array([phi1, theta1]) #in which point for interpol. from theta, phi spher.coord.                       
                    #pointNew = np.array([x1, y1]) #single cart point x,y for interpol. from theta, phi spher.coord.                       
                    resInterp = interpn(pointsSphAll, self.W, pointNew)
                    resInterp = resInterp[0]
                    dataPlane[i,j] = resInterp
                else:
                    dataPlane[i,j] = dataSpher[i,j] #resInterp

                x1, y1 = np.sin(theta1)*np.cos(phi1), np.sin(theta1)*np.sin(phi1) # spher to cart                   
                xPlane[i], yPlane[j] = x1, y1  
                #print(f"{x1=:.3}, {y1=:.3}, {resInterp=:.3}") # ---> value of fun in new point
# - - - - - - - -
        print("Plotting...")
        #cmap = plt.colormaps['jet']
        #norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)

        fig, (ax0, ax1) = plt.subplots(nrows=2)
        X, Y = np.meshgrid(xPlane,yPlane)
        im = ax0.pcolormesh(X, Y, dataPlane , cmap=cm.jet,shading='auto' )
        fig.colorbar(im, ax=ax0)
        ax0.set_title("data in XY-plane") 
        ax0.set_xlabel("x"); ax0.set_ylabel("y");

        X, Y = np.meshgrid(pp,tt)
        cf1 = ax1.pcolormesh(X, Y, dataSpher, cmap=cm.jet,shading='auto' )
        fig.colorbar(cf1, ax=ax1)
        #ax1.set_title("data in sphere") 
        #ax1.set_xlabel(r"$\phi$"); ax1.set_ylabel(r"$\theta$"); 
        ax1.set_ylabel(r'$\theta (rad)$');
        ax1.set_xlabel(r'$\phi (rad)$');
        ax1.set_title(r'$|W| (dBi)$ in spher. coord.')

        fig.tight_layout()
        print("Done. \nLeaving PlotFig8_XY.")
        #plt.show()        

# - - - - - - - - PlotFig8- - - - - - - - - - - - - - - -
    def PlotFig8(self, info1="Fig", info2=None):  
        print(f"{info1}")   
        #fig = plt.figure(figsize=plt.figaspect(1))
        theta,phi = self.theta,self.phi
        
        fig = plt.figure(figsize =(5+1+1, 5),num=info1)
        ax = plt.axes(projection ='3d')
        
        if self.isLog10 == True:
            surf = ax.plot_surface(theta,phi,10*np.real(np.log10(self.W)), rstride=1, cstride=1, cmap=cm.jet,
                                    linewidth=0, antialiased=False)
        else:
            surf = ax.plot_surface(theta,phi,10*np.real((self.W)), rstride=1, cstride=1, cmap=cm.jet,
                                 linewidth=0, antialiased=False)
             
        plt.title(f'f = {self.f/1000000000} GHz')
        ax.set_xlabel(r'$\theta (rad)$');
        ax.set_ylabel(r'$\phi (rad)$');
        ax.set_zlabel(r'$|W| (dBi)$', rotation=90);
            
        fig.colorbar(surf, shrink=0.5, aspect=10) 
        ax.view_init(elev, azim)
        if info2 != None:
                plt.suptitle(info1+". "+info2)
        plt.tight_layout() 
        #print("End Fig8")
        plt.show()
# - - - - - - - PlotFig9- - - - - - - - - - - - - - - - -    
    def PlotFig9(self, info1="Fig", info2=None):     
            print(f"{info1}")        
            ## 1--------------  
            #fig = plt.figure(figsize=plt.figaspect(2))
            nn=1
            fig = plt.figure(num=info1)
            ax = fig.add_subplot(1,2,1);
            xx = 180/pi*self.theta[1,:]
            yy1 = self.EPLANE
            yy1 = np.array(yy1)
            yy1 = yy1.T
            yy = np.real(np.array(self.EPLANE))#[:,nn])
            plt.plot(xx,np.real(yy1[:,0]))
            #plt.plot(xx,yy)
            #plt.plot(180/pi*self.theta[1,:],np.array(self.EPLANE))
            # plt.plot([-25, -25],[-30, 0],'--b')
            # plt.plot([25, 25],[-30, 0],'--g')
            # plt.plot([-90, 90],[-13.6, -13.6],'--k');
            plt.title('E-Plane');
            plt.xlabel(r'$LOAD \leftarrow \theta (Deg) \rightarrow INPUT$');
            plt.ylabel('Directivity (dBi)');
            plt.grid(True)
            #plt.xlim([-90, 90])
           # plt.ylim([-30, 0])
            # set(gca,'XLim',[-90 90]);
            # set(gca,'YLim',[-30 0]);

            ## 2--------------  
            ax = fig.add_subplot(1,2,2);

            yy1 = self.HPLANE
            yy1 = np.array(yy1)
            yy1 = np.real(yy1.T)
            yy = np.real(np.array(self.EPLANE)[:,nn])
            plt.plot(xx,yy1[:,0])

            #plt.plot(180/pi*self.theta[1,:],self.HPLANE[:,0]);
            plt.title('H-Plane');
            plt.xlabel(r'$\theta (Deg)$');
            plt.ylabel('Directivity (dBi)');

            if info2 != None:
                    plt.suptitle(info1+". "+info2)
            plt.tight_layout() 
            plt.grid(True)
            plt.show()
# - - - - - - - MainCalc- - - - - - - - - - - - - - - - -
    def MainCalc(self, info01="Fig", info02=None, saveMLab=0):    
        ColorPrintG("Entering ClNF2FF_NearFar_MainCalc...")
        if 0:
            x3 = np.arange(-5.01, 5.01, 0.25)
            ini_array1 = np.array([[1, 2, 3], [2, 4, 5], [1, 2, 3]])
            result = ini_array1.ravel()

        if 0:
            dtheta = 0.05
            dphi = 0.05
            theta=np.arange(-pi/2+dtheta,pi/2-dtheta,dtheta);
            phi=np.arange(0+dphi,pi-dphi,dphi);
            theta, phi = np.meshgrid(theta, phi)    

            tn1 = np.array([1, 4])
            tn2 = np.tile(np.array([2, 4]), (1, floor(len(theta[1,:])/2) - 1, 1)).ravel()
            tn3 = np.concatenate((tn1,tn2,[1]))

            e_theta = np.concatenate((np.array([1, 4]),np.tile( np.array([2, 4]), (1, floor(len(theta[1,:])/2) - 1, 1)).ravel(),[1]))
            tmp1=1 

        if self.isShowFig1 == True:              
            self.PlotFig1(info1=info01+"Fig1", info2="Plotting freq.domain:")

        if self.isShowFig2 == True:      
            self.PlotFig1(info1=info01+"Fig2", info2="Plotting time domain:")

        M, N = self.xpoints, self.ypoints     
        M, N = int(M), int(N)
        x_step, y_step = self.dictOfAll1['x_step'], self.dictOfAll1['y_step']    
        dx, dy = (x_step) / 1000, (y_step) / 1000
        
        # See equations (16-10a) and (16-10b) in Balanis
        a=dx*(M-1); # The length of the scanned area in the x direction [m], M = a/dx + 1, (17-10a)
        b=dy*(N-1); # The length of the scanned area in the y direction [m]

        #dx = pi/kxo (17-11a)
        # where kxo and kyo are real numbers and represent the largest magnitudes of kx and ky ,
        # respectively, such that f(kx, ky) about 0 for |kx | > kxo or |ky | > kyo

        # At the grid sample points, the tangential electric field components, Ex and Ey, are
        # recorded. The subscripts x and y represent, respectively, the two polarizations of the
        # probe. The procedure for probe compensation is neglected here. A previously performed
        # characterization of the probe is used to compensate for its directional effects in what
        # is essentially an application of its “transfer function.” The electric field components
        # over the entire plane can be reconstructed from the samples taken at the grid points,
        # and each is given by

        # Using (17-12a) and (17-12b), fx and fy of (17-7a) and (17-7b) can be evaluated,
        # using a FFT algorithm, at the set of wavenumbers explicitly defined by the discrete
        # Fourier transform and given by

        # kx = 2pi m/ M*dx (- M/2<= m <= M/2 -1, page 1021

        self.x=np.arange(-a/2,a/2, a/(M-1));
        self.y=np.arange(-b/2,b/2, b/(N-1));
        self.z0=0.006;

        MI = 4 * M; #2**(ceil(log2(M))+1);
        NI = 4 * N #2**(ceil(log2(N))+1);

        m, n = np.arange(-MI/2,MI/2-1,1), np.arange(-NI/2,NI/2-1,1)
        
        k_X_Rectangular=2*pi*m/(MI*dx); # see Balandis (17-13a,b)
        k_Y_Rectangular=2*pi*n/(NI*dy)

        self.k_X_Rectangular, self.k_Y_Rectangular = k_X_Rectangular, k_Y_Rectangular

        [k_Y_Rectangular_Grid, k_X_Rectangular_Grid] = np.meshgrid(k_Y_Rectangular,k_X_Rectangular);

        #dtheta, dphi = 0.05, 0.05 #OK
        dtheta, dphi = 0.02, 0.02
        
        # theta=np.arange(-pi/2+dtheta,pi/2-dtheta,dtheta)
        # phi=np.arange(0+dphi,pi-dphi,dphi);

        if 1:
            dtheta, dphi = 0.02, 0.02        
            theta=np.arange(-pi/2+dtheta*0, pi/2-dtheta*0, dtheta)
            phi=np.arange(0+dphi*0, pi-dphi*0, dphi)
        else:
            theta = np.linspace(-pi/2, 0, 2)
            phi = np.linspace(0, 2*pi, 100)  
        
        
        theta, phi = np.meshgrid(theta, phi)

        self.theta, self.phi = theta, phi        

        Index = 1
        NF_X_Complex = np.zeros((N-1,M-1), dtype=complex)
        NF_Y_Complex = np.zeros((N-1,M-1), dtype=complex)   
        EPLANE, HPLANE = [], [] #np.zeros(()) 
        f_IndexMax = self.IndFinal
        f_IndexMin = self.IndInit
        smallNmb = self.smallNmb
        for f_Index in range(f_IndexMin,f_IndexMax+0): 
            self.f_Index = f_Index
                 
            f = self.freq.T[f_Index]
            print(f"{f_Index=}, {f=}")  
            self.f = f
            lambda0 = c/f
            k0=2*pi/lambda0
            print(f"{k0=}")
            try:
                tmp11 = (k0**2-k_X_Rectangular_Grid**2-k_Y_Rectangular_Grid**2)
                tmp11 = np.complex128(tmp11)
                #k_Z_Rectangular_Grid = np.sqrt(k0**2-k_X_Rectangular_Grid.T**2-k_Y_Rectangular_Grid.T**2);
                k_Z_Rectangular_Grid = np.sqrt(tmp11);
            except:
                pass
            
            field2dData1 = self.field2dData1
            field2dData2 = self.field2dData2

            
            for iy in range(0,N-1):
                for ix in range(0,M-1):                
                    # NF_X_Complex[ix, iy] = self.field2dData[ix, iy][0,f_Index+1] #OK               
                    # NF_Y_Complex[ix, iy] = self.field2dData[ix, iy][0,f_Index+1]
                    # mlab: NF_X_Complex(ix,iy)=sdata.s21{iy,ix}(f_Index)
                    if self.isDebug == True:
                        NF_X_Complex[ix, iy] = field2dData1[ix, iy]['vectT'][f_Index+0]                
                        NF_Y_Complex[ix, iy] = field2dData2[ix, iy]['vectT'][f_Index+0]                 
                    else:
                        #tmp5 = field2dData1[ix, iy][0,f_Index+1]                
                        NF_X_Complex[ix, iy] = field2dData1[ix, iy][0,f_Index+0]                
                        NF_Y_Complex[ix, iy] = field2dData2[ix, iy][0,f_Index+0]                  
        
            

            if self.isLog10 == True:
                self.NF_X_Magnitude = 20*np.log10(np.abs(NF_X_Complex)+smallNmb) # !!??
                self.NF_Y_Magnitude = 20*np.log10(np.abs(NF_Y_Complex)+smallNmb); #yplot1 = 20*np.log10(np.abs(yy)) 
            else:
                self.NF_X_Magnitude = 20*(np.abs(NF_X_Complex)+smallNmb) # !!??
                self.NF_Y_Magnitude = 20*(np.abs(NF_Y_Complex)+smallNmb);
            # - - - - - - Fig.3 - - - -
            if self.isShowFig3 == True:  
                self.PlotFig3(info1=info01+"Fig3", info2=r"$NF ~ E_{x,y} ~ magnitudes ~ vs ~ x,y$")
                
            f_X_Rectangular = np.fft.ifftshift(np.fft.ifft2(NF_X_Complex, s = [MI-1, NI-1]))
            f_Y_Rectangular = np.fft.ifftshift(np.fft.ifft2(NF_Y_Complex, s = [MI-1, NI-1]))
        
            f_Z_Rectangular=-(f_X_Rectangular*k_X_Rectangular_Grid+f_Y_Rectangular*k_Y_Rectangular_Grid)/k_Z_Rectangular_Grid;
            
            
            if self.isLog10 == True:
                f_X_Rectangular_Magnitude=20*np.log10(np.abs(f_X_Rectangular)+smallNmb);
                f_Y_Rectangular_Magnitude=20*np.log10(np.abs(f_Y_Rectangular)+smallNmb);
                f_Z_Rectangular_Magnitude=20*np.log10(np.abs(f_Z_Rectangular)+smallNmb);

            else:
                f_X_Rectangular_Magnitude=20*(np.abs(f_X_Rectangular)+smallNmb);
                f_Y_Rectangular_Magnitude=20*(np.abs(f_Y_Rectangular)+smallNmb);
                f_Z_Rectangular_Magnitude=20*(np.abs(f_Z_Rectangular)+smallNmb);

            
            self.f_X_Rectangular_Magnitude,self.f_Y_Rectangular_Magnitude,self.f_Z_Rectangular_Magnitude \
                = f_X_Rectangular_Magnitude,f_Y_Rectangular_Magnitude,f_Z_Rectangular_Magnitude

            # fig4 ---------------------------- 
            if self.isShowFig4 == True:   
                self.PlotFig4(info1=info01+"Fig4", info2="$f_{x,y,z}~rectangular ~magnitudes ~ vs~ k_x, k_y$")
                
            x_kx = k_X_Rectangular.T.ravel()
            y_ky = k_Y_Rectangular.T.ravel()
            points = (x_kx, y_ky)
        
            xnew = k0*np.sin(theta)*np.cos(phi)
            ynew = k0*np.sin(theta)*np.sin(phi)
        
            point=(xnew,ynew) 

            f_X_Spherical = interpn(points,np.abs(f_X_Rectangular.T),point);
            #f_X_Spherical = griddata(points,np.abs(f_X_Rectangular.T),point, method='cubic')
            f_Y_Spherical = interpn(points,np.abs(f_Y_Rectangular.T),point);
            f_Z_Spherical = interpn(points,np.abs(f_Z_Rectangular.T),point);
        
            self.f_X_Spherical, self.f_Y_Spherical, self.f_Z_Spherical = f_X_Spherical, f_Y_Spherical, f_Z_Spherical

            r = 10000 #??
            C = 1j*(k0*np.exp(-1j*k0*r))/(2*pi*r) #Eq.(12.111), p.693, Ed.4 Balanis
            Etheta = C*(f_X_Spherical*np.cos(phi)+f_Y_Spherical*np.sin(phi));
            Ephi = C*np.cos(theta)*(-f_X_Spherical*np.sin(phi)+f_Y_Spherical*np.cos(phi));
            self.Etheta, self.Ephi = Etheta, Ephi

            #%[Etheta,Ephi]=ProbeCorrection(Etheta,Ephi,theta,phi,f);
            W = 1/(2*120*pi)*(Etheta*np.conj(Etheta)+Ephi*np.conj(Ephi)); #field energy
            W = np.real(W)
            self.W = W

            U = np.abs(Etheta)**2 + np.abs(Ephi)**2           
        
            # Calculation of radiated power through numerical integration
        
            #e_theta = [1 4 repmat([2 4], 1, floor(length(theta[1,:])/2) - 1) 1];
            # repmat Repeat copies of array
        
            e_theta = np.concatenate((np.array([1, 4]),np.tile(np.array([2, 4]) \
                                        #, (1, floor(len(theta[1-1,:])/2) - 1, 1)).ravel(),[1])) # is inserted ,[1]
                                        , (1, floor(len(theta[1-1,:])/2) - 1, 1)).ravel())) # is inserted ,[1]
            
            #e_phi = [1 4 repmat([2 4], 1, floor(length(phi(:,1))/2) - 1) 1];
            e_phi = np.concatenate((np.array([1, 4]),np.tile(np.array([2, 4]) \
                                        #, (1, floor(len(phi[1,:])/2) - 1, 1)).ravel(),[1]))
                                        , (1, floor(len(theta[1-1,:])/2) - 1, 1)).ravel())) # is inserted ,[1]
            
            P = dphi*dtheta*np.sum(np.sum(U*(e_theta.T*e_phi)*np.abs(np.sin(theta))))/9;
            
            D = 4*pi*U/P;
            U_Co = (np.abs(Etheta*np.cos(phi)-Ephi*np.sin(phi)))**2
            U_Cross = (np.abs(Etheta*np.sin(phi)+Ephi*np.cos(phi)))**2

            D_Co = 4*pi*U_Co/P;
            D_Cross = 4*pi*U_Cross/P;

            if self.isShowFig5 == True:      
                self.PlotFig5(info1=info01+"Fig5", amp1 = D_Co, amp2 = D_Cross, info2=r"$f_{x,y} ~ vs ~ \phi, \theta$")

            if self.isShowFig6 == True:  
                self.PlotFig6(info1=info01+"Fig6", info2=r"$20log_{10}(|f_{x,y,z} sph.| ~ vs ~ \theta,\phi$")  

            if self.isShowFig7 == True:  
                self.PlotFig7(info1=info01+"Fig7", info2=r"$20log_{10}(|E_{\theta\phi}| ~ vs ~\theta,\phi$)")
        
            if self.isShowFig8 == True:
                self.PlotFig8_XY(info1=info01+"Fig8", info2=r"$10log_{10}(W) ~ vs ~ \theta,\phi$")  
                self.PlotFig8(info1=info01+"Fig8", info2=r"$10log_{10}(W) ~ vs ~ \theta,\phi$")

            if 1: #OK
            # malab: sz = size(A) returns a row vector whose elements are the lengths 
            # of the corresponding dimensions of A. For example, if A is a 3-by-4 matrix, 
            # then size(A) returns the vector [3 4].
                #W_Size=size(W);
                W_Size = W.shape # W is Ephi 
                #EPLANE[Index,:]=10*np.log10(W(floor(W_Size(2)/2),:))-max(10*np.log10(W(floor(W_Size[2]/2),:)));
                
                if self.isLog10 == True:
                    ee = 10*np.log10(W[floor(W_Size[2-1]/2),:]+0*smallNmb) \
                        - np.max(10*np.log10(W[floor(W_Size[2-1]/2),:]+0*smallNmb))
                    
                    hh =  10*np.log10(W[1,:]+0*smallNmb)-np.max(10*np.log10(W[1,:]+0*smallNmb));             
                    
                else:
                    ee = 10*(W[floor(W_Size[2-1]/2),:]+0*smallNmb) \
                        - np.max(10*(W[floor(W_Size[2-1]/2),:]+0*smallNmb))
                    
                    hh =  10*(W[1,:]+0*smallNmb)-np.max(10*(W[1,:]+0*smallNmb));                                 
            
            EPLANE.append(ee)
            HPLANE.append(hh)
            Index=Index+1;
        
        ####endregion   
        # end for f_index
        self.EPLANE, self.HPLANE = EPLANE, HPLANE

        if self.isShowFig9 == True:   
            self.PlotFig9(info1=info01+"Fig9", info2="E-plane, H-plane") 

        if saveMLab == True:
            self.SaveToMLab_NF(infoFName=self._fNameClass + "FromCl_NF")    

        ColorPrintG("Leaving ClNF2FF_NearFar_MainCalc.")    
    
    #save RESULTS EPLANE HPLANE Hologram_Slots_X_Magnitude Hologram_Slots_Y_Magnitude 
    # Hologram_Slots_X_Phase Hologram_Slots_Y_Phase freq
    # - - - - - SaveToMLab_NF - - - -
    def SaveToMLab_NF(self, infoFName: str):
        pathInfo = "C:/tmp/"
        # fName = "MyFile"+infoFName+".mat"
        fName = "File_" + infoFName + "D_FarFld.mat"
        fName = pathInfo + fName
        mdict = {
            "theta_NF": self.theta, 
            "phi_NF": self.phi,
            "Etheta_NF": self.Etheta,
            "Ephi_NF": self.Ephi, 
            "W_NF": self.W,
            "X_Magnitude_NF": self.NF_X_Magnitude,
            "Y_Magnitude_NF": self.NF_Y_Magnitude,
            #X, Y = np.meshgrid(self.x*1000, self.y*1000) 
            "xCoord_NF":self.x,
            "yCoord_NF":self.y,
            "info_NF": self._InfoNF
        }
        # os.path.splitext("/path/to/some/file.dat")[0] ---> /path/to/some/file
        fName = os.path.splitext(fName)[0]  # without extention
        fName = ChangeFileName(fName, exten=".mat")
        scipy.io.savemat(fName, mdict)
        ColorPrintR("Saved: " + fName)

# - - - - - - - - - Main- - - - - - - - - - - - -    
if __name__ == "__main__":

    from tkinter import messagebox
    import sys

    answer = messagebox.askokcancel("Question","Do you want to execute Main in Cl_NF2FF_NearFar?")
    if answer == False:
        sys.exit("\nExit Main.\n")

    str6 = 9*" - - -" 
    ColorPrintY("\n"+str6)
    ColorPrintY("\nStart:\n")

    fMatName2 = "scanarray_pol1_h6mm-10_2_2009.mat"            
    sdata1 = GetVarFromMatFile("sdata", fMatName2)            
    dictOfAll1 = CreateDictOfData(sdata1)    
            
    freq = dictOfAll1['freq']
    N = len(freq.T)
    freq = freq.reshape(N)
    f_start = dictOfAll1['fstart'] #freq[1-1]
    f_stop = dictOfAll1['fstop'] #freq[N-1]
    
    df = (f_stop - f_start)/(N - 1)
    dt = 1/(N*df)

    t = np.arange(0,N-1+1)*dt;   
    t = t.reshape(N) 
    x = c* t; 
    
    ypoints = dictOfAll1['ypoints']
    xpoints = dictOfAll1['xpoints']    

    IndInit = 200-0
    IndFinal = 200+1
    isDebug = True
    #isDebug = False   

    # if isDebug == True:
    #     freq = np.arange(1.,N+1,1)
    #     freq *= 1e9

    #isLog10 = True
    isLog10 = False


    paramsToCalc = [dictOfAll1, freq, f_start, f_stop, t, x, xpoints, ypoints \
                    , IndInit, IndFinal, isDebug, isLog10]

    if 1: #isShowFigs
        isShowFig1 = False
        isShowFig2 = False
        isShowFig3 = False
        isShowFig4 = False
        isShowFig5 = False
        isShowFig6 = False
        isShowFig7 = False
        isShowFig8 = False
        isShowFig9 = False

        # isShowFig1 = True
        # isShowFig2 = True
        # isShowFig3 = True
        # isShowFig4 = True
        # isShowFig5 = True
        # isShowFig6 = True
        isShowFig7 = True
        isShowFig8 = True
        isShowFig9 = True

    if 1: #isSaveFigs
        isSaveFig1 = False
        isSaveFig2 = False
        isSaveFig3 = False
        isSaveFig4 = False
        isSaveFig5 = False
        isSaveFig6 = False
        isSaveFig7 = False
        isSaveFig8 = False
        isSaveFig9 = False

        # isSaveFig1 = True
        # isSaveFig2 = True
        # isSaveFig3 = True
        # isSaveFig4 = True
        # isSaveFig5 = True
        # isSaveFig6 = True
        isSaveFig7 = True
        isSaveFig8 = True
        isSaveFig9 = True    

    paramsFigsShow = [isShowFig1,isShowFig2,isShowFig3,isShowFig4,isShowFig5,isShowFig6,isShowFig7,isShowFig8,isShowFig9]
    paramsFigsSave = [isSaveFig1,isSaveFig2,isSaveFig3,isSaveFig4,isSaveFig5,isSaveFig6,isSaveFig7,isSaveFig8,isSaveFig9]

    #cl_NearFar = Cl_NearFar(paramsToCalc, paramsFigsShow, paramsFigsSave)
    #cl_NearFar = Cl_NearFar(paramsToCalc, paramsFigsShow)
    cl_NearFar = Cl_NearFar()
    cl_NearFar.MainCalc()

    ColorPrintY("\nFinish.")
    ColorPrintY(str6+"\n")