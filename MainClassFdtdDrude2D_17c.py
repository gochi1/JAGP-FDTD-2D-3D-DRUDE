# ver. 311
the_version = "v11py_2D_10e"
# region import
import concurrent.futures
import time
import sys
import time
#import FreeSimpleGUI as sg    
import PySimpleGUI as sg

from scipy import signal
from icecream import ic
import matplotlib.pyplot as plt
import matplotlib.patches as patches
#import matplotlib.colors as mcolors
import addcopyfighandler
from ArchFDTD_17c import IndexTracker,StrToFloatFun,CreatePML3D,CreatePML2D,GenerateRandomSocs2D,ScrollArray3D, ColorLines
from ArchFDTD_17c import WalledOneCylinder,SaveArr3D,GenerateTwoQD,readDict,SliceFromCenter3D,calcAverageArrayTime2

from ArchFDTD_17c import ColorPrintG,ColorPrintY,ColorPrintR,ColorPrintC,ColorPrintM,Plot3D,Plot3D_1, CalcArrWithDetails

from ArchFDTD_17c import SaveLists_to_columnsCSV3,SaveLists_to_columnsCSV4,SaveLists_to_columnsCSV5, MakeLinSpaceAll

from ArchFDTD_17c import printListOfSocs,show_images,RemovePMLfrom3D,CalcFFT2,ChangeFileName,timerBgn
from ArchFDTD_17c import VectCross,CalcIPR1,PlotPopulForAllSocs,PlotPolarisdForAllSocs,Cluster3D,precision_round

from ArchFDTD_17c import CreateStrToCSV1,CreateStrToCSV2,CreateStrToCSV3,CreateStrToCSV4,CreateStrToCSV5,CreateStrToCSV6

from ArchFDTD_17c import calcAverage,Calc_JqpInCNT_vs_T,Calc_JqpTotal_vs_Time,Calc_JqpInSingleCnt_vs_Time,Calc_JqpTotalAverH_vs_TimeSimple

from ArchFDTD_17c import Calc_JqpTotalAverH_vs_Time_Advan, CalcAverPolarisdForAllSocs, GridInfo, PlotPhotCurrForAllSocs
from ArchFDTD_17c import fit_func, CalcFitting, CalcCriticPlot, GenerateCicleSocs2D, Plot_3x1, CalcTspSoc_all, InsertPeriodicSocsInGrid

from ArchFDTD_17c import Compare2, CalcPhotCurrForAllSocsSimple2, SplitPlotX3, CalcCcorSEM_EDOF,WriteDynamicsBgn,dB_map_2D_1
from fdtdDrudeClass_17c import DrudeObject1  # , MetamaterialObject1

# from fdtd.grid import VACUUM_PERMITTIVITY,SPEED_LIGHT,VACUUM_PERMEABILITY
from fdtd.grid import Grid,curl_H,curl_E
# ,SPEED_LIGHT,VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY

from tkinter import messagebox

import fdtd
import os
import scipy.io
#import random
import numpy as np
from ODE_bgn_17c import Equation4lvl
import time
#import math
from pathlib import Path
import json

import fdtd.backend as bd
from Cl_NF2FF_NearFar_17c import Cl_NearFar 
fdtd.set_backend("numpy")
from fdtd.constants import mu0, eps0, c  # SPEED_LIGHT,VACUUM_PERMEABILITY
# endregion

MU00 = mu0  # VACUUM_PERMEABILITY; #[H/m] magnetic permeability of free space
EPSILON00 = eps0  # VACUUM_PERMITTIVITY
SPEED_LIGHT: float = c  # [m/s] speed of light

#plt.style.use('ggplot') 
#import seaborn; seaborn.set()

ic.configureOutput(prefix="\t\tic debug| ==> ")
ic.disable()
# ic.ensable()

# - - - - - - - - ExtractVector- - - - - - - - - - - - -
def ExtractVector(list0, i, n):
    vec = list0[i*n: (i+1)*n]
    return vec
# - - - - - - - - - class MainClass_2D - - - - - - - - - - - -
class MainClass_2D:
    # region methods
    def __init__(
        self,
        LengthScale=1e-6,
        indRefr=1.35,
        sizeXYBgn=100,  # computing domain in xy-plane with pml
        shiftCNT=10,    # shift from the left side a first cylinder
        hCyl=1,
        ampPlaneSoc=0,
        drudeSigmaE=1e-4,
        drudeGammaE=1e-3,
        drudeOmegaP=2e15,
        iStepC=6,       # step dX between centers of cylinders in array
        jStepC=6,       # step dY between centers of cylinders
        drudeOmegaPh=1e-3,
        seed=1,
        tFin=14,
        randRegime=1,
        zBgn=48,
        cylsX=6,        #cylinders total in X direction in array
        cylsY=6,        #cylinders total in Y direction        
        dim=2,
        NSoc=1,
        Nz=0,
        width=0.7,
        tOff=10,
        animFld=False,
        diExt=10,
        wlengthSoc=1550e-9,
        debug=0,
        saveMLab=0,
        calcNF=0,
        laserFact=1.0,
        omegaA=1e1,
        choiseOfRegime="",
        spaceShift="0, 20, 0",
        regPlaneSoc=0,
        geomSocInfo="Random",
        whatCalc="I vs Wp",
        isShowCorrelPlot = False,
        widthExtPump = 100.0
        # showVisAnim = True
    ):
        self.whatCalc = whatCalc
        self.isShowCorrelPlot = isShowCorrelPlot
        self.isCalcNearFar = calcNF        
        #numCylsInX = 10
        self._numCylsInX = cylsX
        self._numCylsInY = cylsY
        
        self._LengthScale = LengthScale
        self._indRefr = indRefr
        self._sizeBgn = sizeXYBgn
        self._pmlBgn = 10 #int(pmlBgn)
        self._hCyl = hCyl
        self._ampPlaneSoc = ampPlaneSoc        

        self._NSocsOutCyls = -1 #NSoc
        
        self._seed = seed
        self._tFin = int(tFin)
        self._randRegim = randRegime
        
        self._zBgn = int(zBgn)
        
        self._dim = dim
        self._NSoc = NSoc
        self._Nz = int(Nz)
        self._width = width
        self._tOff = tOff
        self.animFld = animFld
        self._diamExt = int(diExt)
        self._wlengthSoc = wlengthSoc
        self._isDebug = debug
        self._isSaveMLab = saveMLab
        self._isSaveMLab3D = False
        # self._hasShowEnerAndPer = False
        self._hasShowEnerAndPer = True

        self._drudeSigmaE = drudeSigmaE
        self._drudeOmegaP = drudeOmegaP
        self._drudeGammaE = drudeGammaE        

        self._drudeEpsInfinRel = indRefr**2  # debug bgn
        self._iStepC = iStepC        
        self._jStepC = jStepC        

        iShiftCNT = jShiftCNT = shiftCNT
        self._iShiftCNT, self._jShiftCNT = iShiftCNT, jShiftCNT

        self._drudeMuInfinRel = 1  # drudeMuInfinRel

        self._drudeOmegaP = StrToFloatFun(drudeOmegaP)
        self._drudeOmegaPh = StrToFloatFun(drudeOmegaPh)

        self._drudeObject = None
        # self._isAllowCenter = True
        self._isAllowCenter = False
        self._ampLaserSoc = laserFact
        self._ex = []
        self._ey = []
        self._ez = []
        self._hx = []
        self._hy = []
        self._hz = []
        self._filtered_arrList = []
        self._gridEnerTotal = []
        # print(self)

        self._intensTot = 0  # accumulating:
        self._intensTot0 = 0  # accumulating:
        self._intensTotX = 0
        self._intensTotY = 0
        self._intensTotZ = 0
        self._showProgress = False

        # self._zBgn = int((self._sizeBgn-2*self._pmlBgn)/2); #!!experem
        # self._fNameMain = f'tF={self._tFin}di={self._diamExt}wi={self._width}ind={self._indRefr}'
        self._ampl1 = 1.0
        self._ampl2 = 1.0
        # ampls. of 2-point socs

        self._tIntern1 = []
        self._N0List = []
        self._N1List = []
        self._N2List = []
        self._N3List = []
        self._t2 = []
        self._EE1 = []

        self._IntensTotList = []
        self._IntensAverTotList = []

        self._IntensXTotList = []
        self._IntensYTotList = []
        # self._IntensZTotList=[]
        self._IntenSmoothed = []
        self._IntensTotListList = []

        self._FieldEnerTotList = []
        self._FieldEnerAverTotList = []

        self._i_aXArray = []
        self._i_aYArray = []
        self._i_aZArray = []
        self._i_absAverT = []        
        
        self._P_aXArray = []
        self._P_aYArray = []
        self._P_aZArray = []

        self._listOmegaP = []
        self._listIPR = []
        self._listLocalis = []
        self._list_JqpTotal = []
        self._list_JqpTotalAver = []
        self._list_gridEnerTotal2_List = []
        self._t2ListList = []

        self._omegaA = omegaA
        if 0: #self._isDebug == True:
            # self._ampl1=0.0; self._ampl2=1.0e115; # ampls. of 2-point socs
            # self._ampl1=1.0; self._ampl2=0.0; # ampls. of 2-point socs
            self._ampl1 = 0.0
            self._ampl2 = 0.0
            # ampls. of 2-point socs
            ColorPrintM(
                f"\tDebug={self._isDebug} ---> ampl1={self._ampl1}, ampl2={self._ampl2}"
            )
        self._choiseOfRegime = choiseOfRegime
        self._accepted_strings = {"Save plots png", "Save plots 2D y 3D png"}

        self._mmValue = 0
        self._fieldInCenter = []
        self._xf = []
        self._yfN1 = []
        self._yfP_aX = []
        self._spaceShift = spaceShift.split(",")  # spaceShift
       
        s1 = f"wp={self._drudeOmegaP:.2E}tF={self._tFin}di={self._diamExt}wi={self._width}"

        s2 = f"sd={self._seed}ind={self._indRefr}lf={self._ampLaserSoc}wa={self._omegaA}shf={spaceShift}NSocs={self._NSoc}cyl={self._numCylsInX}"
        self._fNameClass = s1 + s2

        self._fNameClass += "_" + str(self._dim) + "D"
        self._PlotPopulForAllSocs = []
        self._PlotPolarisdForAllSocs = []
        self._PlotPhotCurrForAllSocs = []        

        self._regPlaneSoc = regPlaneSoc        

        self._polarField, self._orient = "*", "*" 
        if regPlaneSoc == 1:
            self._polarField, self._orient = "y", "x"
        elif regPlaneSoc == 2:
            self._polarField, self._orient = "y", "z"    
        
        # - - - - - - - various params - - - - - - - - - - - -  - - - - -
        ColorPrintM(f"\n 2D: {geomSocInfo=}\n")
        self.strGeomSocInfoArr = strGeomSocInfo = geomSocInfo.split(',') 
        
        self.GeomSocs = strGeomSocInfo[0]
        self.GeomSocsPar = float(strGeomSocInfo[1])
        
        self._NSocsOutCyls = -1
        #self._hasCalcIPR = True
        self._hasCalcIPR = False
        self._hasCalcElCurrentCNT = not self._hasCalcIPR       

        self._useRandSocs = (self.GeomSocs == "RandSocs")
        self._usePeriodicSocs = (self.GeomSocs == "PeriodicSocs")
        #self._useCylSocs = self.GeomSocs == "CylSocs"
        self._useCassiniSocs = (self.GeomSocs == "CassiniSocs")
        self._displCassini = 0

        self._numbSuns = 0
        #self._NSocsOutCyls = 0
        #self._hasCalcIPR = False
        self._hasCalcElCurrentCNT = not self._hasCalcIPR

        #self._useSocsInCyls = True # <---cicle distribution of socs
        self._useSocsInCyls = False # <---random distribution of socs

        # - - - - - - -

        self._InitN1 = self._InitN2 = 2e-3
        self._InitN0 = 1e-3; self._InitN3 = 0.995 #OK
        #self._InitN3 = 1e-3; self._InitN0 = 0.995 #debug
        ColorPrintM(f"Init populations 2D: {self._InitN0=},{self._InitN1=},{self._InitN2=},{self._InitN3=}")

        self.FoundFitt=[]
        #self.whatCalc = "Unknown"
        self.diffsAllWpCorrs = []
        
        self.isGcCollect = True
        #self.isGcCollect = False
# - - - - use only in command-line without GUI! - - -
        #self.isUseFuturePool = True #with prigressbar panel
        self.isUseFuturePool = False #without prigressbar panel        
        self.infoCorr="_2d--"
        self.p_absAverT=[]
        self.listCorrAllwpIJ = []

        self.isShowVisual  = animFld                
        self.widthExtPump = widthExtPump #!!??
    # - - - - - - - end __init - - -
        
    # - - - - - - - CreateWalledCylinders- - - - - - - - - - - - - - -
    def CreateWalledCylinders(
        self, grid, lenObj, indRefr, info, isDrude=False
    ) -> tuple[fdtd.Grid, str]:
        print("Entering CreateWalledCylinders:")
        start2 = time.time()
        nSystemSize = grid.Nx  # +0*2*20
        nSystemCenter = int(nSystemSize / 2)
        pmlWidth = self._pmlBgn
        diamCyl = self._diamExt
        if grid.Nz > 1:
            hCyl = grid.Nz - 2 * pmlWidth
        else:
            hCyl = 1
        NSoc = self._NSoc

        # hasDebugOmegaA = True
        hasDebugOmegaA = False
        if hasDebugOmegaA == True:  #!!debug
            ##wlengthSocTmp = (2*np.pi/self._LengthScale)*self._omegaA #!!debug
            # wlengthSocTmp = (2*np.pi/1)*self._omegaA #!!debug OK
            # self._wlengthSoc = wlengthSocTmp
            # ColorPrintR(f"\n\t --> lengthSoc={self._wlengthSoc:0.3}")
            # ColorPrintR(f"\n\t --> lengthSocTmp={wlengthSocTmp:0.3}")
            lambda0 = self._wlengthSoc * self._LengthScale
            freq = SPEED_LIGHT / lambda0
            w_a_Dim = freq
            w_aDimLess = w_a_Dim * lambda0 / SPEED_LIGHT

            # w_a_Tmp = 2*np.pi/self._wlengthSoc
            self._omegaA = w_aDimLess
            ColorPrintR(
                f"\n\t {hasDebugOmegaA=} --> self._omegaA = w_aDimLess={w_aDimLess:0.3}"
            )
        else: #hasDebugOmegaA = False
            ColorPrintG(f"\n\t {hasDebugOmegaA=} --> {self._omegaA=:0.3}")
        
        isPointSoc = True        
        periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT # mkm to nm
        if 1:
            period = periodSoc
        else:  # debug
            period = 1550e-9 / SPEED_LIGHT

        if self._isAllowCenter == True:
            if isPointSoc == True:  # put soc. in the center
                grid[
                    nSystemCenter, nSystemCenter, nSystemCenter * 1 - 1
                ] = fdtd.PointSource(period=periodSoc, name="pntsoc in center", pulse = not isPointSoc)
            else:
                grid[
                    nSystemCenter, nSystemCenter, pmlWidth : nSystemSize - 2 * pmlWidth
                ] = fdtd.LineSource(period=periodSoc, name="lineSource in center")
        
        x = y = np.linspace(-1, 1, diamCyl)
        X, Y = np.meshgrid(x, y)
        width = self._width
        conductivityExt = self._drudeSigmaE
        print(f"diamCyl={diamCyl:.3g}, hCyl={hCyl:.3g}, width={width:.3g}")
        circle_mask = X**2 + Y**2 < 1
        circle_mask2 = X**2 + Y**2 > 1 - width

        if isDrude == True:
            drudeSigmaE = self._drudeSigmaE
            drudeOmegaPe = self._drudeOmegaP
            drudeGammaE = self._drudeGammaE            
        
        iShiftCNT, jShiftCNT = self._iShiftCNT, self._jShiftCNT
        
        ii0 = pmlWidth + 1 + iShiftCNT
        ii1 = ii0 + lenObj
        jj0 = pmlWidth + 1 + jShiftCNT
        jj1 = jj0 + lenObj

        if 1: # OK, use only that!!            
            iStep = int(self._iStepC)
            jStep = int(self._jStepC)  
            n6 = self._numCylsInX

        print(f"Use {n6}x{n6} array CNT, iStep={iStep}")

        self._fName = self._fNameClass + "cyl" + str(n6)
        permittivity = np.ones((1 * diamCyl, 1 * diamCyl, hCyl, 1)) \
            + circle_mask[:, :, None, None] * circle_mask2[:, :, None, None] \
            * (indRefr**2 - 1
        )  

        nx, ny, nz, nu = np.shape(permittivity)  # calc aver.permittivity
        for i in range(1, nx - 1):
            for j in range(1, ny - 1):  # average of refr.index on space
                for k in range(1, nz - 1):  # average of refr.index on space
                    for u in range(1, nu - 1):  # average of refr.index on space
                        permittivity[i, j, k, u] = (
                            1.0
                            / (4 * 4)
                            * (
                                permittivity[i - 1, j - 1, k - 1, u - 1]
                                + permittivity[i + 1, j - 1, k - 1, u - 1]
                                + permittivity[i - 1, j + 1, k - 1, u - 1]
                                + permittivity[i + 1, j + 1, k - 1, u - 1]
                                + permittivity[i - 1, j - 1, k + 1, u - 1]
                                + permittivity[i + 1, j - 1, k + 1, u - 1]
                                + permittivity[i - 1, j + 1, k + 1, u - 1]
                                + permittivity[i + 1, j + 1, k + 1, u - 1]
                                + permittivity[i - 1, j - 1, k - 1, u + 1]
                                + permittivity[i + 1, j - 1, k - 1, u + 1]
                                + permittivity[i - 1, j + 1, k - 1, u + 1]
                                + permittivity[i + 1, j + 1, k - 1, u + 1]
                                + permittivity[i - 1, j - 1, k + 1, u + 1]
                                + permittivity[i + 1, j - 1, k + 1, u + 1]
                                + permittivity[i - 1, j + 1, k + 1, u + 1]
                                + permittivity[i + 1, j + 1, k + 1, u + 1]
                            )
                        )
        
        for i3 in range(n6):
            for j3 in range(n6):
                if isDrude == True:
                    drudeSigmaE = self._drudeSigmaE
                    drudeOmegaPe = self._drudeOmegaP
                    drudeGammaE = self._drudeGammaE
                    drudeRelEpsInfin = permittivity**2

                    tupleDrudeESubsystem = tuple(
                        (drudeSigmaE, drudeOmegaPe, drudeGammaE, drudeRelEpsInfin)
                    )
                    if 1: #OK, debug with tri
                        grid[
                            ii0 + i3 * iStep : ii1 + i3 * iStep,
                            jj0 + j3 * jStep : jj1 + j3 * jStep,
                            0,
                        ] = DrudeObject1(
                            tupleE=tupleDrudeESubsystem,
                            permittivity=permittivity,
                            grid=grid,                            
                            name=f"DrudeObject1.cylinder: [{i3},{j3}]",
                        )
                    else: #tri debug
                        sq = np.sqrt(3)
        
                        centerx = i3
                        centery = np.sqrt(3) * j3 
                        grid[
                            centerx,
                            centery,
                            0,
                        ] = DrudeObject1(
                            tupleE=tupleDrudeESubsystem,
                            permittivity=permittivity,
                            grid=grid,
                            name="DrudeObject1.cylinder: " + str(i3) + str(j3),
                        )

                        centerx = i3-0.5
                        centery = np.sqrt(3) * (j3+0.5) 
                        grid[
                            centerx,
                            centery,
                            0,
                        ] = DrudeObject1(
                            tupleE=tupleDrudeESubsystem,
                            permittivity=permittivity,
                            grid=grid,
                            name="DrudeObject1.cylinder: " + str(i3+0.5) + str(j3+0.5),
                        )
                        tmp88 = 1
                else:  # isDrude == False
                    grid[
                        ii0 + i3 * iStep : ii1 + i3 * iStep,
                        jj0 + j3 * jStep : jj1 + j3 * jStep,
                        pmlWidth : grid.Nz - pmlWidth,
                    ] = fdtd.AbsorbingObject(
                        permittivity=permittivity,
                        conductivity=conductivityExt,
                        name="Absorb.cylinder: " + str(i3) + str(j3),
                    )
        socInfo = "T" if isPointSoc == True else "F"
        #infoGeneral2D = f"Energy: NSoc={NSoc}[{self._NSocsOutCyls}],nEx={indRefr},dEx={diamCyl},wd={self._width},pntSc={socInfo}"  
        infoGeneral2D = f"NSoc={NSoc},nEx={indRefr},dEx={diamCyl},wd={self._width},pntSc={socInfo}"  

        end2 = time.time()
        print("\n\t\t--> " + timerBgn(start2, end2), end="\r")
        print("Leaving CreateWalledCylinders.")
        return (grid, infoGeneral2D)
    # - - - - - - - end CreateWalledCylinders- - - - - - - - - - - - - - -
    # - - - - - - - CreateManyWalledCylinders- - - - - - - - - - - - - - -
    def CreateManyWalledCylinders(
        self, grid, lenObj, indRefr, info
    ) -> tuple[fdtd.Grid, str]:
        
        print("Entering CreateManyWalledCylinders:")
        nSystemSize = grid.Nx + 0 * 2 * 20
        nSystemCenter = int(nSystemSize / 2)

        isPointSoc = True
        pmlWidth = self._pmlBgn
        
        periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT # mkm to nm
        if self._isAllowCenter == True:
            if isPointSoc == True:  # put soc. in the center
                grid[
                    nSystemCenter, nSystemCenter, nSystemCenter * 1 - 1
                ] = fdtd.PointSource(period=periodSoc, name="pntsoc in center", pulse = not isPointSoc)
            else:
                grid[
                    nSystemCenter, nSystemCenter, pmlWidth : nSystemSize - 2 * pmlWidth
                ] = fdtd.LineSource(period=periodSoc, name="lineSource in center")

                # ## Circular Object
        indRefrExt, indRefrInt = self._indRefr, 1.1  # 1.5
        # dExt, dInt = nSystemCenter, 30 #4 #40 #30-20
        dExt, dInt = 40, 30
        conductivityExt, conductivityInt = 1e-14, 1e-17

        grid = WalledOneCylinder(
            nSystemSize,
            diameterExt=dExt,
            wallWidth=int((dExt - dInt) / 2),
            hCyl=nSystemSize - 2 * pmlWidth,
            indRefrExt=indRefrExt,
            conductivityExt=conductivityExt,
            conductivityInt=conductivityInt,
            indRefrInt=indRefrInt,
            grid=grid,
            info="Walled cylinder.",
        )
        socInfo = "T" if isPointSoc == True else "F"
        infoGeneral2D = f"Energy: nEx={indRefrExt},dEx={dExt},nIn={indRefrInt},dIn={dInt},pntSc={socInfo}"  #',t={tFin}'
        print("Leaving CreateManyWalledCylinders.")
        return (grid, infoGeneral2D)
    # - - - - - - end CreateManyWalledCylinders
    # endregion
    # - - - - - - - - - - MainClassCalcFDTD_2D- - - - - - - - - - - - -
    def MainClassCalcFDTD_2D(self):
        print("\n--->\n" + self.ToString() + "<---\n")
        start_time = time.time()
        import numpy as np
        import matplotlib.pyplot as plt
        #np.random.seed(self._seed)
        # OneMicron = 1e-6
        # WAVELENGTH = OneMicron #1.55*OneMicron #1550e-9  #1550 nm = 1.55 um = 1.55 1*OneMicronm
        LengthScale = self._LengthScale
        SPEED_LIGHT: float = c  # [m/s] speed of light

        indRefr = self._indRefr  # 1.15+0*0.3
        sizeXYBgn = self._sizeBgn

        N = int(sizeXYBgn)  

        grid = fdtd.Grid(  # in meters
            (N, N, 1),  # 2D
            # grid_spacing=0.05 * WAVELENGTH,
            grid_spacing=0.1 * LengthScale,
            permittivity=1.0,
            permeability=1.0,
        )  # grid
        
        # boundaries
        pmlWidth = self._pmlBgn

        if grid.Nz > 1:
            grid = CreatePML3D(grid, pmlWidth)  # ---> grid
        else:
            grid = CreatePML2D(grid, pmlWidth)  # ---> grid
        # - - - - - - start - - - - - - - -
        ColorPrintC(f"Nx={grid.Nx}, Ny={grid.Ny}, Nz={grid.Nz}")
        # nxPos0 = self._hCyl*grid.Nx/10
        # nyPos0 = grid.Ny/10/2
        # nzPos0 = 1.005*grid.Nz/10/2
        # x0 = nxPos0*LengthScale; y0 = nyPos0*LengthScale; z0 = nzPos0*LengthScale; # um
        # periodTime = LengthScale / SPEED_LIGHT #!!?OK  #1e-6*1e-8=1e-14 sec--> 1THz !!?

        ColorPrintY("Generate nano-structure...")
        NSoc = self._NSoc  # 150*0 # sources number

        if 0:  #!!debug
            ##wlengthSocTmp = (2*np.pi/self._LengthScale)*self._omegaA #!!debug
            # wlengthSocTmp = (2*np.pi/1)*self._omegaA #!!debug OK
            # self._wlengthSoc = wlengthSocTmp
            # ColorPrintR(f"\n\t --> lengthSoc={self._wlengthSoc:0.3}")
            # ColorPrintR(f"\n\t --> lengthSocTmp={wlengthSocTmp:0.3}")
            lambda0 = self._wlengthSoc * self._LengthScale
            freq = SPEED_LIGHT / lambda0
            w_a_Dim = freq
            w_aDimLess = w_a_Dim * lambda0 / SPEED_LIGHT #!!?

            # w_a_Tmp = 2*np.pi/self._wlengthSoc
            self._omegaA = w_aDimLess
            ColorPrintR(f"\n\t debug--> self._omegaA = w_aDimLess={w_aDimLess:0.3}")
        else:
            ColorPrintG(f"\n\t nodebug--> self._omegaA = {self._omegaA:0.3}")
            
        periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT #!!?
        # T=lambda/c, k=omega/c, lambda=2pi/k, 2pi*k=1/lambda=2pi*omega/c = f/c, c/lambda=f; T=1/f=lambda/c

        #GridInfo(grid)

        ColorPrintY("Generate sources...")
        ColorPrintG(
            f"{NSoc=}, lengthSoc={self._wlengthSoc*self._LengthScale:.3}m, f = {SPEED_LIGHT/(self._wlengthSoc*self._LengthScale)*1e-12:.3}THz, periodSoc={periodSoc:.3}sec"
        )
        wPLc = self._drudeOmegaP * self._LengthScale / SPEED_LIGHT
        ColorPrintG(
            f"Drude wP={self._drudeOmegaP}Hz = {self._drudeOmegaP*1e-9}GHz = {self._drudeOmegaP*1e-14}THz, wp*L/c = {wPLc:.3E}"
        )
        seed0 = int(self._seed * 1)

        # if NSoc == 2: # two QD
        #     #spaceShift = [10, 30, 10] #OK!
        #     spaceShift = self._spaceShift #[0, 30, 0] #OK!
        #     (grid, NSoc) = GenerateTwoQD(NSouce = NSoc, grid = grid, periodSoc = periodSoc, seed = seed0, ampls = [self._ampl1, self._ampl2], spaceShift = spaceShift)
        # else: #NSoc != 2
        #     (grid, NSoc) = GenerateRandomSocs2D(NSouce = NSoc, grid = grid, periodSoc=periodSoc, seed = seed0)
        # print(f'At t=0 the number of random sources={len(grid.sources)}.')

        # region Generate nano-structure        
        tFin = self._tFin
        infoGeneral2D = ""
        self.stiched_permittivity2D_1 = []
        # region structurs
        if 1:  # structurs            
            lenObj = self._diamExt             

            if 1:  # geom == 4: #CreateWalledCylinders Drude
                (grid, infoGeneral2D) = self.CreateWalledCylinders(
                    grid, lenObj, indRefr, "info", isDrude=True
                )
                
                if 1:
                    self.stiched_permittivity2D_1 = self.ShowStiched_permittivity(grid, "Stiched_permittivity"
                )
                    
            # if geom == 5: #CreateMetamatCylinders Drude
            #     if (self._isDebug == True):
            #         (grid,infoGeneral2D) = self.CreateMetamatCylinders(grid, lenObj, indRefr, "info", isDrude=False) #!!debug absorb.cyls
            #     else:
            #         (grid,infoGeneral2D) = self.CreateMetamatCylinders(grid, lenObj, indRefr, "info", isDrude=True)
                       
            if NSoc == 2:  # two QD
                spaceShift = self._spaceShift  # [0, 30, 0] #OK!
                (grid, NSoc, NSocsOutCyls) = GenerateTwoQD(
                    NSouce=NSoc,
                    grid=grid,
                    periodSoc=periodSoc,
                    seed=seed0,
                    ampls=[self._ampl1, self._ampl2],
                    spaceShift=spaceShift,
                )
            else:  # NSoc != 2        

                if self._usePeriodicSocs == True:                    
                    periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT
                    (grid, NSocsOutCyls, arrNodesX, arrNodesY) = InsertPeriodicSocsInGrid(grid = grid, isShowSocs=False
                                , periodSoc=periodSoc,spaceStep = grid.grid_spacing, numCylsInX=self._numCylsInX                                 
                                , numCylsInY=self._numCylsInY, disp=int(self._iStepC), gamMC=0.91)
                            
                if self._useRandSocs == True:
                    (grid, NSoc, NSocsOutCyls) = GenerateRandomSocs2D(
                        NSouce=NSoc, grid=grid, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                )
                    
                if self._useCassiniSocs == True:
                    if 3 > len(self.strGeomSocInfoArr) > 2:
                       a0 = float(self.strGeomSocInfoArr[2])
                       displCassini = 0
                    elif len(self.strGeomSocInfoArr) > 3:
                        a0 = float(self.strGeomSocInfoArr[2])
                        displCassini = float(self.strGeomSocInfoArr[3])
                    else:
                       a0=10  
                       displCassini = 0 
                    
                    [grid, NSoc, NSocsOutCyls] = GenerateCicleSocs2D( #circ socs
                        NSouce=NSoc, grid=grid, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT \
                            , disp=50+displCassini, radXY=self.GeomSocsPar, regimSocs="Cassini", scaleInXY=a0
                    )     

                
                # NSocsOutCyls is number of sources beyond of the material objects of grid (cylinders)
            # print(f'At t=0 the number of random sources + central source = {len(grid.sources)}.')
            self._NSocsOutCyls = NSocsOutCyls
            ColorPrintY(
                f"Init random sources = {NSoc},  number of sources out of cyls = {NSocsOutCyls}."
            )
            NSoc = len(grid.sources)
        # endregion
        
        print(f"{grid=}")
        GridInfo(grid)
        # printListOfSocs(grid, 'Initially sources')
        tFin = self._tFin
        infoGeneral2D += f",t={tFin},nOut={self._NSocsOutCyls},lmb={self._wlengthSoc:.3}"
        tAll = range(0, tFin + 1)  # 0, 1, 2
        tOff = self._tOff
        print(f"At t=0 the number of sources={len(grid.sources)}, tOff={tOff}, laserFact={self._ampLaserSoc}")
        
        # region Laser
        if 1:  # Laser
            # region yParams
            yParams = np.zeros((22 - 4))
            yParams[0] = gammaA = 3e-1
            yParams[1] = omegaA = self._omegaA  # 10+33+0.5
            yParams[2] = zetaA = 2.96
            yParams[3] = gammaB = 4.67
            yParams[4] = omegaB = 18.4
            yParams[5] = zetaB = 96
            yParams[6] = gammaE = gammaA
            yParams[7] = omegaE = omegaA
            yParams[8] = zetaE = zetaA
            yParams[9] = gammaH = gammaB
            yParams[10] = omegaH = omegaB
            yParams[11] = zetaH = zetaB
            yParams[12] = tau32 = 1
            yParams[13] = tau30 = 1
            yParams[14] = tau21 = 50  # /5
            yParams[15] = tau10 = 5

            yParams[16] = twoLvlCoeff = 0
            yParams[17] = timeRandPhase0 = 0
            # endregion

            widthExtPump = self.widthExtPump            
            equation4lvl = Equation4lvl(yParams, widthPump0=widthExtPump)  # calc.population N0...N3
            print(equation4lvl.ToString())
            # print(equation4lvl.ToString())

            # region yInitArray
            nSocs = len(grid.sources)
            yInitArray = np.zeros((16, nSocs))

            if 1:
                yInitArray[0, 0] = 0.00001  # = P_aX
                yInitArray[1, 0] = 0  # = i_aX
                yInitArray[2, 0] = 0.00001  # = P_aY
                yInitArray[3, 0] = 0  # = i_aY
                yInitArray[4, 0] = 0.00001  # = P_aZ
                yInitArray[5, 0] = 0  # = i_aZ
                yInitArray[6, 0] = 0.00001  # = P_bX
                yInitArray[7, 0] = 0  # = i_bX
                yInitArray[8, 0] = 0.00001  # = P_bY
                yInitArray[9, 0] = 0  # = i_bY
                yInitArray[10, 0] = 0.00001  # = P_bZ
                yInitArray[11, 0] = 0  # = i_bZ
                yInitArray[12, 0] = self._InitN0 #0.001  # = N0
                yInitArray[13, 0] = self._InitN1 #0.002  # = N1
                yInitArray[14, 0] = self._InitN2 #0.002  # = N2                
                yInitArray[15, 0] = self._InitN3 #0.001  # = N3 #debug
                 
            if nSocs > 1:
                for ii in range(1, nSocs):
                    yInitArray[0, ii] = yInitArray[0, 0]  # = P_aX
                    yInitArray[1, ii] = yInitArray[1, 0]  # = i_aX
                    yInitArray[2, ii] = yInitArray[2, 0]  # = P_aY
                    yInitArray[3, ii] = yInitArray[3, 0]  # = i_aY
                    yInitArray[4, ii] = yInitArray[4, 0]  # = P_aZ
                    yInitArray[5, ii] = yInitArray[5, 0]  # = i_aZ
                    yInitArray[6, ii] = yInitArray[6, 0]  # = P_bX
                    yInitArray[7, ii] = yInitArray[7, 0]  # = i_bX
                    yInitArray[8, ii] = yInitArray[8, 0]  # = P_bY
                    yInitArray[9, ii] = yInitArray[9, 0]  # = i_bY
                    yInitArray[10, ii] = yInitArray[10, 0]  # = P_bZ
                    yInitArray[11, ii] = yInitArray[11, 0]  # = i_bZ
                    yInitArray[12, ii] = yInitArray[12, 0]  # = N0
                    yInitArray[13, ii] = yInitArray[13, 0]  # = N1
                    yInitArray[14, ii] = yInitArray[14, 0]  # = N2
                    yInitArray[15, ii] = yInitArray[15, 0]  # = N3
            # endregion

            print("Start Laser calculations:")
            tAll = range(1, tFin)  # 0, 1, 2
            tInit = 0

            IntensAverTotList = []
            IntensAverXArray = []
            IntensAverYArray = []
            IntensAverZArray = []

            FieldEnerTotList = []
            FieldEnerAverTotList = []
            IntensTotList = []
            IntensXList = []
            IntensYList = []
            IntensZList = []
            FieldEzTotList = []

            N0Curr_list = []
            N1Curr_list = []
            N2Curr_list = []
            N3Curr_list = []
            N0Sum_list = []
            N1Sum_list = []
            N2Sum_list = []
            N3Sum_list = []

            P_aXCurr_list = []
            P_aYCurr_list = []
            P_aZCurr_list = []
            i_aXCurr_list = []
            i_aYCurr_list = []
            i_aZCurr_list = []

            P_aXSum_list = []
            P_aYSum_list = []
            P_aZSum_list = []
            i_aXSum_list = []
            i_aYSum_list = []
            i_aZSum_list = []

            tFin_list = [0]
            soc0 = grid.sources[0]
            periodSoc = soc0.period
            freqSoc0 = soc0.frequency

            ColorPrintG(
                f"\tDimLess_parameter = f*L/c={freqSoc0*self._LengthScale/SPEED_LIGHT:0.3}"
            )

            coordinates = []  # show cluster of socs
            socsInGrid=0
            for i in range(nSocs):
                socsInGrid += 1                
                coordinates.append([grid.sources[i].x, grid.sources[i].y, 0])
            averCoord = np.average(coordinates, axis=0)
            print(f"Center of mass = {averCoord}")

            info = f"{socsInGrid=}, w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr},[{self._numCylsInX},{self._numCylsInY}]"
            '''
            isTSP3D = False
            if isTSP3D == True and len(grid.sources)>3:
                xClustPlot, yClustPlot, zClustPlot = CalcTspSoc_all(grid.sources, socsInGrid)
                zClustPlot = None # for 2D case only              

                Cluster3D(coordinates, 23 + 1, info, xClustPlot, yClustPlot, zClustPlot)
            '''    


            if len(grid.sources)>3:
                xClustPlot, yClustPlot, zClustPlot = CalcTspSoc_all(grid.sources, socsInGrid)
                zClustPlot = None # for 2D case only              

            Cluster3D(coordinates, 23 + 1, info, xClustPlot, yClustPlot, zClustPlot)

            JqpTotal_List = []
            JqpTotalAver_List = []
            gridEnerTotal2_List = []
            #if 0: #OK
            if self.isUseFuturePool == False:
                sg.theme('Dark Red')
                BAR_MAX = tFin
                # layout the Window
                layout = [[sg.Text(f'{self.strGeomSocInfoArr},socs={socsInGrid},tF{tFin},[{self._numCylsInX},{self._numCylsInY}]')],
                        [sg.ProgressBar(BAR_MAX, orientation='h', size=(30+0,20), key='-PROG-')],
                        [sg.Cancel()]]

                # create the Window
                windowPrBar0 = sg.Window(f'2D wP={self._drudeOmegaP:.1e},wthPmp={self.widthExtPump}', layout)
                #winProgBar = sg.Window(f'3D wP={self._drudeOmegaP:.1e},widthPump={self.widthExtPump:0.1e}', layout)
                        
            isShowVisual = self.isShowVisual 

            if isShowVisual == True:
                simfolder = grid.save_simulation("FDTD_Bgn")  # initializing environment to save simulation data
                print(simfolder)
                #WriteDynamicsBgn(grid,simfolder)
                #mlt0=2.751
                #mlt0=1.751
                mlt0=1.1
                nPml = int(mlt0*self._pmlBgn); nX = self._sizeBgn; nY=nX 
                grid[nPml:(nX-nPml), nPml:(nY-nPml), 0] = fdtd.BlockDetector(name="detector")
                #nPml = 30-6 #debug
                # nPml = 30+6 #debug
                #grid[nPml:(nX-nPml), nPml:(nY-nPml), 0] = fdtd.BlockDetector(name="detector")
            
            for i, t in enumerate(tAll):
                if self.isUseFuturePool == False:
                    event, values = windowPrBar0.read(timeout=10) #OK
                    if event == 'Cancel' or event == sg.WIN_CLOSED:
                        break
                        # update bar with loop value +1 so that bar eventually reaches the maximum
                    windowPrBar0['-PROG-'].update(i+1)
                # for all the grid!!!:
                #!!!
                grid.step()  # !<<-->> that is all in one: grid.update_E();  grid.update_H(); grid.time_steps_passed += 1
                if isShowVisual == True:
                    #grid.visualize(z=self._zBgn, animate=True, index=i, save=True, folder=simfolder)
                    grid.visualize(z=0, animate=True, index=i, save=True, folder=simfolder)
                    txtAux1 = f"{i=:3.0f},w_p={self._drudeOmegaP:.1E},[{self._numCylsInX}"
                    txtAux2 = f",{self._numCylsInY}],nEx={self._indRefr},dEx={self._diamExt}"
                    txtAux = txtAux1+txtAux2
                    plt.title(txtAux, fontsize=10)
                    print(txtAux,end="\r")
                #!!!
                
                socCurrentPowerList = []
                t0 = tInit
                tFin = t
                tStepODE = 0.01 # OK
                #tStepODE = 1e-4 # debug
                print(                    
                    f"passed={grid.time_steps_passed},t0={t0}->tFin={t},wP={self._drudeOmegaP:.3e}",
                    end="\r",
                )                

                tFin_list.append(t - 0)
                if len(tFin_list) > 3 - 2 + 0:
                    tFin_list.remove(tFin_list[0])

                    yInit = []
                    for j in range(0, nSocs):
                        xx, yy, zz = (
                            grid.sources[j].x,
                            grid.sources[j].y,
                            grid.sources[j].z,
                        )  # get j-source [there are exactly nSocs sources!]
                        vectFieldInPosSoc = grid.E[
                            xx, yy, zz
                        ]  # get field value in the position of j-source position
                        
                        if t > tOff:  # take off sources
                            #!!vectFieldInPosSoc = np.zeros_like(vectFieldInPosSoc)
                            ColorPrintM(f"\r{t=}>{tOff}, so in points of socs: vectFieldInPosSoc = 0, laserFact={self._ampLaserSoc}!",sEnd="\r")
                            self._ampLaserSoc = 0.0 # deb!!
                            #print(f"{t=}>{tOff}, so in points of socs: vectFieldInPosSoc = 0!", end="\r")                            
                            #print(f"{t=}>{tOff}, so in points of socs: vectFieldInPosSoc = 0!")                            

                        if (
                            np.isnan(vectFieldInPosSoc[0]) == True
                            or np.isnan(vectFieldInPosSoc[0]) == True
                            or np.isnan(vectFieldInPosSoc[0]) == True
                        ):
                            ColorPrintR(f"t={t}, vectFieldInPosSoc[0]={vectFieldInPosSoc[0]}")
                            vectFieldInPosSoc = [0.0, 0.0, 0.0]
                            ColorPrintY(str(vectFieldInPosSoc[0]))
                        # solution eq. for P,i,N vs tIntern at fixed E:
                        # print(f'Init ODE: t0={t0},tFin={tFin},yInit[14]={yInit[14]:.4},yInit[15]={yInit[15]:.4}')

                        # - ODE --->>
                        yInit[:] = yInitArray[:, j]
                        tol = 1e-10
                        result_odeint = equation4lvl.MainEquation4lvl(
                            vectorE=vectFieldInPosSoc,
                            t0=t0,
                            tFin=tFin,
                            tStepODE=tStepODE,
                            yInit=yInit,
                            tol=tol,
                        )  # use in ODE
                        # <<----

                        # used for all sources!
                        # get result ODE for current tFin:
                        N0, N1 = (
                            result_odeint[:, 12],
                            result_odeint[:, 13],
                        )  # get populations from ODE
                        N2, N3 = result_odeint[:, 14], result_odeint[:, 15]

                        P_aX = result_odeint[:, 0]
                        i_aX = result_odeint[:, 1]
                        P_aY = result_odeint[:, 2]
                        i_aY = result_odeint[:, 3]
                        P_aZ = result_odeint[:, 4]
                        i_aZ = result_odeint[:, 5]
                        P_bX = result_odeint[:, 6]
                        i_bX = result_odeint[:, 7]
                        P_bY = result_odeint[:, 8]
                        i_bY = result_odeint[:, 9]
                        P_bZ = result_odeint[:, 10]
                        i_bZ = result_odeint[:, 11]
                        # - - - accomulate current values to list
                        N0Curr_list = N0.tolist()
                        N1Curr_list = N1.tolist()
                        N2Curr_list = N2.tolist()
                        N3Curr_list = N3.tolist()

                        P_aXCurr_list = P_aX.tolist()
                        P_aYCurr_list = P_aY.tolist()
                        P_aZCurr_list = P_aZ.tolist()

                        i_aXCurr_list = i_aX.tolist()
                        i_aYCurr_list = i_aY.tolist()
                        i_aZCurr_list = i_aZ.tolist()

                        N0Sum_list.append(N0Curr_list)
                        N1Sum_list.append(N1Curr_list)
                        N2Sum_list.append(N2Curr_list)
                        N3Sum_list.append(N3Curr_list)

                        P_aXSum_list.append(P_aXCurr_list)
                        P_aYSum_list.append(P_aYCurr_list)
                        P_aZSum_list.append(P_aZCurr_list)
                        
                        i_aXSum_list.append(i_aXCurr_list)
                        i_aYSum_list.append(i_aYCurr_list)
                        i_aZSum_list.append(i_aZCurr_list)

                        ampSocVect = np.zeros((3))
                        cosRand = 1  # no random
                        # if 0:  # without field, debug
                        #     amp = self._ampLaserSoc * t
                        #     socCurrentPowerList.append(amp)  # debug
                        # else: # with field
                        if 1:    
                            ampTmp = self._ampLaserSoc
                            ampSocVect[0] = ampTmp * (i_aX[-1] + i_bX[-1]) * cosRand
                            # x-component  (dPax/dt+dPbx/dt)
                            ampSocVect[1] = ampTmp * (i_aY[-1] + i_bY[-1]) * cosRand
                            # y-component  (dPay/dt+dPby/dt)
                            ampSocVect[2] = ampTmp * (i_aZ[-1] + i_bZ[-1]) * cosRand
                            # z-component  (dPaz/dt+dPbz/dt)
                            # ampRes = np.abs(ampSocVect[0]) # only x-component, right part of M.Eq. = (dPax/dt+dPbx/dt)
                            # ampRes = np.abs(ampSocVect[1]) # only y-component, right part of M.Eq. = (dPay/dt+dPby/dt)
                            ampRes = np.abs(
                                ampSocVect[2]
                            )  # only y-component, right part of M.Eq. = (dPaz/dt+dPbz/dt)
                            socCurrentPowerList.append(
                                ampRes
                            )  # add socs for given j and t
                        tIntern1 = np.arange(0, tFin, tStepODE)

                        # region modify IC for different j-socs
                        yInitArray[0, j] = P_aX[-1]  # = result_odeint[:,0][-1]
                        yInitArray[1, j] = i_aX[-1]  # = result_odeint[:,1][-1]
                        yInitArray[2, j] = P_aY[-1]  # = result_odeint[:,2][-1]
                        yInitArray[3, j] = i_aY[-1]  # = result_odeint[:,3][-1]
                        yInitArray[4, j] = P_aZ[-1]  # = result_odeint[:,4][-1]
                        yInitArray[5, j] = i_aZ[-1]  # = result_odeint[:,5][-1]
                        yInitArray[6, j] = P_bX[-1]  # = result_odeint[:,6][-1]
                        yInitArray[7, j] = i_bX[-1]  # = result_odeint[:,7][-1]
                        yInitArray[8, j] = P_bY[-1]  # = result_odeint[:,8][-1]
                        yInitArray[9, j] = i_bY[-1]  # = result_odeint[:,9][-1]
                        yInitArray[10, j] = P_bZ[-1]  # = result_odeint[:,10][-1]
                        yInitArray[11, j] = i_bZ[-1]  # = result_odeint[:,11][-1]
                        yInitArray[12, j] = N0[-1]  # modify init cond.
                        yInitArray[13, j] = N1[-1]
                        yInitArray[14, j] = N2[-1]
                        yInitArray[15, j] = N3[-1]
                    # endregion
                    # - - - - - - end loop for j all socs
                    #factor = 1e-0
                    # printListOfSocs(grid, f'Partial final, t={t}')
                    # printListOfSocs(grid, f'Before modify Partial final, t={t}')
                    self.ModifyAmplOfSocs(
                        grid,
                        periodSoc,                        
                        socCurrentPowerList=socCurrentPowerList,
                        freq=freqSoc0,
                    )
                    # printListOfSocs(grid, f'After modify Partial final, t={t}')

                    # Ex = grid.E[:, :, 0, 0]; Ey = grid.E[:, :, 0, 1]; Ez = grid.E[:, :, 0, 2]
                    # Hx = grid.H[:, :, 0, 0]; Hy = grid.H[:, :, 0, 1]; Hz = grid.H[:, :, 0, 2]

                    Ex = grid.E[:, :, :, 0]
                    Ey = grid.E[:, :, :, 1]
                    Ez = grid.E[:, :, :, 2]
                    Hx = grid.H[:, :, :, 0]
                    Hy = grid.H[:, :, :, 1]
                    Hz = grid.H[:, :, :, 2]

                    self._ex = Ex
                    self._ey = Ey
                    self._ez = Ez
                    # use in CalcSurfaceAverIntensTotal
                    self._hx = Hx
                    self._hy = Hy
                    self._hz = Hz

                    FieldEzTotList.append(Ez)

                    [
                        IntensAverTot,
                        IntensAverX,
                        IntensAverY,
                        IntensAverZ,
                    ] = self.CalcSurfaceAverIntensTotal(t)

                    gridEnerTotal = bd.sum(
                        grid.E**2 + grid.H**2, -1
                    )  # density of grid.grid_energy   for time = t
                    gridEnerTotal2 = gridEnerTotal[:, :, 0]
                    # gridEnerTotal2_List.append(gridEnerTotal2)
                    omegaP = self._drudeOmegaP
                    seed = self._seed
                    
                    thisTitle0 = f"Energy,w_p={omegaP:.2e},sd={seed},NSoc={self._NSoc}[{len(grid.sources)}],t={t:.2f},lmb={self._wlengthSoc},[{self._numCylsInX},{self._numCylsInY}]"

                    # https://stackoverflow.com/questions/34230108/smoothing-imshow-plot-with-matplotlib
                    from scipy.ndimage.filters import gaussian_filter

                    filtered_arr = gaussian_filter(gridEnerTotal2, sigma=1.4 + 0.6)
                    hasShow3D = True
                    # hasShow3D = False
                    infoLoc = ""
                    hasShowEnerAndPer = self._hasShowEnerAndPer
                    # hasShowEnerAndPer = True
                    if hasShow3D == True:
                        if int(t + 1) % 20 == 0 or t == 2:
                            #gridEnerTotal2_List.append(gridEnerTotal2)
                            filtered_arr = filtered_arr / np.max(
                                filtered_arr
                            )  # only field
                            #gridEnerTotal2_List.append(filtered_arr) # not gridEnerTotal2 !!
                            #!!gridEnerTotal2_List.append(gridEnerTotal2) # !!
                            if hasShowEnerAndPer == True:  # permitt + energy field
                                # if 1: # permitt + energy field
                                ffiltered_arr = (
                                    0.6 * self.stiched_permittivity2D_1 + filtered_arr
                                )  # OK
                                
                                infoLoc = "_F+Cyl"
                                ffiltered_arr = gaussian_filter(
                                    ffiltered_arr, sigma=1.4 + 0 * 0.6
                                )
                                # Plot3D_1(
                                #     ffiltered_arr,
                                #     info=thisTitle0 + infoLoc,
                                #     hasShowNow=False,
                                # )
                                #isTSP3D = True
                                isTSP3D = False
                                if isTSP3D == True: # and nPointSocs>3: 
                                    if len(grid.sources)>3:            
                                                xPlot,yPlot,_ = CalcTspSoc_all(grid.sources, NSocsOutCyls)                                                
                                                plt.plot(xPlot,yPlot,"--k", linewidth=4)
                                Plot3D_1(
                                        ffiltered_arr,
                                        info=thisTitle0 + infoLoc,
                                        hasShowNow=False,
                                    )                

                            else:
                                infoLoc = "_F"
                                # Plot3D_1(
                                #     filtered_arr,
                                #     info=thisTitle0 + infoLoc,
                                #     hasShowNow=False,
                                #     view0=[90,0]
                                # )
                                #isTSP3D = True
                                isTSP3D = False
                                if isTSP3D == True: # and nPointSocs>3:     
                                    if len(grid.sources)>3:        
                                                xPlot,yPlot,_ = CalcTspSoc_all(grid.sources, NSocsOutCyls)
                                                #plt.plot(yPlot,xPlot,"--r", linewidth=2)
                                                plt.plot(xPlot,yPlot,"--k", linewidth=4)
                                    Plot3D_1(
                                        filtered_arr,
                                        info=thisTitle0 + infoLoc,
                                        hasShowNow=False,
                                        view0=[90,0]
                                    )        

                            if self._choiseOfRegime in self._accepted_strings:
                                fn = "FieldEner_" + self._fName + infoLoc  # +".png"
                                filePath = ChangeFileName(fn)
                                plt.savefig(filePath)
                                print(f"Saved: {filePath}")
                    # Plot3D_1(gridEnerTotal2)

                    # Plot3D_1(gridEnerTotal)
                    # gridEnerTotal = gridEner  # [array] energy total for entries of the grid

                    # IntensTotList.append(gridEnerTotal.sum()) # scalar, energy total sum energies for all the entries of the grid

                    FieldEnerTotList.append(
                        gridEnerTotal.sum()
                    )  # scalar, energy is total sum energies for all the entries of the grid

                    def Average(lst, t):
                        res = sum(lst) / t if t > 0 else 1
                        return res

                    gridEnerAverTotal = Average(FieldEnerTotList, t)
                    FieldEnerAverTotList.append(gridEnerAverTotal)
                    # - - - -
                    IntensTotList.append(
                        gridEnerTotal.sum()
                    )  # scalar, energy total sum energies for all the entries of the grid
                    IntensAverTotList.append(gridEnerAverTotal)  #
                    if 0:  # (gridEnerAverTotal>1):
                        ColorPrintC(
                            f"\n\t{t=:.3f}, {gridEnerAverTotal=:.3E}, omegaA={self._omegaA} ==>> "
                        )
                        answer = messagebox.askokcancel(
                            "Question",
                            f"{gridEnerAverTotal=:.3E}. Do you want to continue?",
                        )
                        if answer == False:
                            # sys.exit("\nExit Main.\n")
                            return
                    
                    IntensXList.append(self._intensTotX)

                    if 1:
                        # Calc_JqpInSingleCnt_vs_Time(grid, JqpInSingleCnt_List, JqpInSingleCntAver_List, timeCurrent, nmbCntShow_jqp) #, tMax, nPoints, gamma, listField3D):
                        # Calc_JqpInCNT_vs_T(grid, nmbCntShow_jqp, JqpMax_List, JqpMaxAver_List, JqpMin_List, JqpMinAver_List, timeCurrent)
                        # Calc_JqpTotal_vs_Time(grid, JqpTotal_List, JqpTotalAver_List, timeCurrent)

                        """average over  spatial length (Nz) or height h for all Cnts:
                        change JqpTotal_List, JqpTotalAver_List
                        """
                        Calc_JqpTotalAverH_vs_TimeSimple(
                            grid, JqpTotal_List, JqpTotalAver_List, t #For this t uses only last CNT --> [-1]
                        )  # change the input parameters: JqpTotal_List, JqpTotalAver_List !!! Uses side effect!!

                    tInit = t

                    # if t > tOff :
                    #     for i, t in enumerate(tAll):
                    #         grid.step()
                    #         if t > tOff and len(grid.sources) >= 0 :
                    #             #print('grid.sources.clear() at t={t}')
                    #             print(f't={t}, before clear the number of sources = {len(grid.sources)}')
                    #             #print(grid.sources)
                    #             grid.sources.clear()
                    #             print(f'Now the number of sources={len(grid.sources)}. Break.')
                    #             break
                    #         print(f't={t}', end = "\r")
                    #     print(f'Now at t={t} the number of sources={len(grid.sources)}')
            # - - - end loop for i,t
            if isShowVisual == True:
                grid.save_data()  # saving detector readings   
                print("grid.save_data() --> Done2") 

                df = np.load(os.path.join(simfolder, "detector_readings.npz"))
                print("np.load(os.path.join(simfolder... --> Done2")
                #fdtd.dB_map_2D(df["detector (E)"])
                import warnings; warnings.filterwarnings("ignore") # TODO: fix plot_detection to prevent warnings
                dB_map_2D_1(df["detector (E)"])
                print("fdtd.dB_map_2D(df --> Done2") 

                print("plt Show wait --> wait...") 
                plt.show() 
                print("show fdtd.dB_map_2D(df --> Done2") 

            if self.isUseFuturePool == False:
                windowPrBar0.close()       #OK
            self._list_gridEnerTotal2_List  = gridEnerTotal2_List
            plt.show()  # plot3D_1
            # - - - - Plot N and P forAllSocs- - - - - -
            if self._choiseOfRegime == "Save multi plots 2D png":
                isShow=False
                AllPlotsPopul = PlotPopulForAllSocs(
                    nSocs,
                    N0Sum_list,
                    N1Sum_list,
                    N2Sum_list,
                    N3Sum_list,
                    tAll,
                    tIntern1,                    
                    self._fName,
                    isShow=False
                )
                AllPlotsPolariz = PlotPolarisdForAllSocs(
                    nSocs,
                    P_aXSum_list,
                    P_aYSum_list,
                    P_aZSum_list,
                    tAll,
                    tIntern1,                    
                    self._fName,
                    isShow=False
                )
                AllPlotsPhotCurr = PlotPhotCurrForAllSocs(
                    nSocs,
                    i_aXSum_list,
                    i_aYSum_list,
                    i_aZSum_list,
                    tAll,
                    tIntern1,                    
                    self._fName,
                    isShow=False
                )

                #np.savetxt('PlotPhotCurrForAllSocs.txt', i_aZSum_list)

                self._PlotPopulForAllSocs = AllPlotsPopul
                self._PlotPolarisdForAllSocs = AllPlotsPolariz
                self._PlotPhotCurrForAllSocs = AllPlotsPhotCurr
            else:
                ColorPrintR("\n!Is not chosen Save multi plots 2D png!\n")
            # - - - - - - - - - -

            N0ListPlt = []
            N1ListPlt = []
            N2ListPlt = []
            N3ListPlt = []

            P_axListPlt = []
            P_ayListPlt = []
            P_azListPlt = []

            i_axListPlt = []
            i_ayListPlt = []
            i_azListPlt = []

            kk = 0  # odd init j souce
            # kk = 1 # even j
            print(f"\ninit kk={kk}")
            for _ in range(max(tAll) + 0):  # len(tIntern1)/2)):
                N0ListPlt.extend(N0Sum_list[kk])
                N1ListPlt.extend(N1Sum_list[kk])
                N2ListPlt.extend(N2Sum_list[kk])
                N3ListPlt.extend(N3Sum_list[kk])

                P_axListPlt.extend(P_aXSum_list[kk])
                P_ayListPlt.extend(P_aYSum_list[kk])
                P_azListPlt.extend(P_aZSum_list[kk])

                i_axListPlt.extend(i_aXSum_list[kk])
                i_ayListPlt.extend(i_aYSum_list[kk])
                i_azListPlt.extend(i_aZSum_list[kk])

                kk += nSocs

            self._N0List = N0ListPlt
            self._N1List = N1ListPlt
            self._N2List = N2ListPlt
            self._N3List = N3ListPlt

            self._P_aXArray = P_axListPlt
            self._P_aYArray = P_ayListPlt
            self._P_aZArray = P_azListPlt
            
            self._i_aXArray = i_axListPlt
            self._i_aYArray = i_ayListPlt
            self._i_aZArray = i_azListPlt

            if 1:  # plot _jqp  vs time
                # ll3 = len(N3ListPlt)
                # print(f'len(tIntern1){len(tIntern1)}, len(N3ListPlt){ll3}')
                # tIntern1b = np.array(tIntern1[:max(tAll)])/tStepODE #  ode_ step_ode #:ll3]
                # plt.plot(tIntern1b, JqpMax_List, tIntern1b, JqpMaxAver_List, tIntern1b, JqpMin_List, tIntern1b, JqpMinAver_List) #, '-o')
                # #plt.plot(tIntern1b, JqpMax_List) #, '-o')
                # plt.grid(True)
                # plt.xlabel('t [time]'); plt.ylabel('$jqp_{max}$')
                # # plt.title(f'JqpMax_List({nmbCntShow_jqp}) vs time, '+f', l={self._ampLaserSoc}, wa={self._omegaA}', fontsize = 12)
                # plt.title(f'JqpMax_List({nmbCntShow_jqp}) vs t, '+f'$\omega_p$={self._drudeOmegaP:.1E}', fontsize = 12)
                # plt.legend(['Jqp_max', '<Jqp_max>','Jqp_min', '<Jqp_min>'])
                # plt.show()

                ll3 = len(N3ListPlt)
                print(f"len(tIntern1){len(tIntern1)}, len(N3ListPlt){ll3}")
                tIntern1b = (
                    np.array(tIntern1[: max(tAll)]) / tStepODE
                )  #  ode_ step_ode #:ll3]
                plt.plot(
                    tIntern1b, JqpTotal_List, tIntern1b, JqpTotalAver_List
                )  # , '-o')
                # plt.plot(tIntern1b, JqpMax_List) #, '-o')
                plt.grid(True)
                plt.xlabel("t [time]")
                plt.ylabel("$jqp_{tot}$")
                
                plt.title(
                    f"Jqp_Tot vs t, "
                    + f"$\omega_p$={self._drudeOmegaP:.1E},[{self._numCylsInX},{self._numCylsInY}]",
                    #+ f"w_p={self._drudeOmegaP:.1E}",
                    fontsize=10,
                )
                plt.legend(["Jqp_Tot", "<Jqp_Tot>"])
                # plt.show()
                
                if self._choiseOfRegime in self._accepted_strings:
                    fn = "Jqp_tot_" + self._fName  # +".png"
                    filePath = ChangeFileName(fn)
                    plt.savefig(filePath)
                    print(f"Saved: {filePath}")
                plt.show()  # Populations N_i                

            # region plot Intens, P_i, i_i for t<t_all
            ll3 = len(N3ListPlt)
            print(f"len(tIntern1){len(tIntern1)}, len(N3ListPlt){ll3}")
            tIntern1a = tIntern1[:ll3]
            NArrSum = (
                np.array(N0ListPlt)
                + np.array(N1ListPlt)
                + np.array(N2ListPlt)
                + np.array(N3ListPlt)
            )

            plt.plot(
                tIntern1[:ll3],
                N0ListPlt,
                tIntern1a,
                N1ListPlt,
                tIntern1a,
                N2ListPlt,
                tIntern1a,
                N3ListPlt,
                tIntern1a,
                NArrSum,
            )
            plt.xlabel("t [time]")
            plt.ylabel("N0, N1, N2, N3")
            plt.title(
                f"N0ListPlt... Population vs time, "
                + f", l={self._ampLaserSoc}, wa={self._omegaA},[{self._numCylsInX},{self._numCylsInY}]",
                fontsize=10,
            )
            plt.grid(True)
            plt.legend(["N0", "N1", "N2", "N3", "N"])
            if self._choiseOfRegime in self._accepted_strings:
                fn = "Popul_" + self._fName  # +".png"
                filePath = ChangeFileName(fn)
                plt.savefig(filePath)
                print(f"Saved: {filePath}")
            plt.show()  # Populations N_i

            print("\n\ttIntern1, N0ListSocs-->")
            self._tIntern1 = tIntern1
            print("\nEnd generation of laser data.")
            # endregion

            # region plot Intens, P_i, i_i for t<t_all
            t2List = np.arange(0, tFin, 1)  # Intensity
            # self._t2, self._IntensTotList, self._IntensAverTotList = t2List, IntensTotList, IntensAverTotList
            self._t2 = t2List
            self._IntensTotList = IntensTotList
            self._IntensAverTotList = IntensAverTotList

            # self._IntensXTotList, self._IntensYTotList, self._IntensZTotList  =
            # plt.plot(t2List, FieldEnerTotList, t2List, IntensTotList, '--') # plot of field (t)

            # self._t2, self._IntensTotList, self._IntensAverTotList = t2List, IntensTotList, IntensAverTotList #OLD
            # plt.plot(t2List, IntensAverTotList, t2List, IntensTotList, '--') # plot of field (t)

            # self._t2, self._IntensTotList, self._IntensAverTotList = t2List, IntensTotList, IntensAverTotList #OLD
            # self._t2 = t2List
            self._FieldEnerTotList = FieldEnerTotList
            self._FieldEnerAverTotList = gridEnerAverTotal
            # plt.plot(t2List, IntensAverTotList, t2List, IntensTotList, '--') # Old plot of field (t)
            plt.plot(
                t2List, FieldEnerAverTotList, t2List, FieldEnerTotList, "--"
            )  # plot of field (t)

            # plt.show()
            # plt.plot(t2List, IntensXList, '-o') # plot of field (t)

            # self.CalcCurrentInCNT(t2List, self._drudeGammaE, self._FieldEnerTotList) #FieldEzTotList)

            from scipy.ndimage.filters import gaussian_filter1d

            if 1:  # plot Intensity
                IntenSmoothed = gaussian_filter1d(IntensTotList, sigma=2)  # 1.25-0.15)
                # self._IntenSmoothed = IntenSmoothed
                plt.plot(t2List, IntenSmoothed)
                plt.xlabel("t [time]")
                plt.ylabel("I_total")  # , N1, N2, N3')
                plt.title(
                    "I_av, I vs time, "
                    + f", lf={self._ampLaserSoc}, wp={self._drudeOmegaP:.1E}, wa={self._omegaA},[{self._numCylsInX},{self._numCylsInY}]",
                    fontsize=10,
                )
                plt.grid(True)
                plt.legend(
                    ["I_av(t)", "I(t)", "I_smth"]
                )  # legend denotes that what color
                if self._choiseOfRegime in self._accepted_strings:
                    fn = "Inten_" + self._fName  # +".png"
                    filePath = ChangeFileName(fn)
                    plt.savefig(filePath)
                    print(f"Saved: {filePath}")
                plt.show()
            if 1:  # plot P
                Pabs = np.sqrt(
                    np.array(P_axListPlt) ** 2
                    + np.array(P_ayListPlt) ** 2
                    + np.array(P_azListPlt) ** 2
                )
                self._P_aXArray = P_axListPlt
                self._P_aYArray = P_ayListPlt
                self._P_aZArray = P_azListPlt
                plt.plot(
                    tIntern1a,
                    P_axListPlt,
                    tIntern1a,
                    P_ayListPlt,
                    tIntern1a,
                    P_azListPlt,
                )
                plt.plot(tIntern1a, Pabs)

                if 0: # problem ---> too long calc for all socs
                    #nSocsLocal = nSocs #for all socs
                    nSocsLocal = 4 #for some 4 socs
                    p_absAverT_AllSocs = CalcAverPolarisdForAllSocs(nSocsLocal
                        , P_aXSum_list,P_aYSum_list,P_aZSum_list
                        , tAll,tIntern1)
                    print(f"{p_absAverT_AllSocs=:.3e}")

                print("Calc.calcAverageArrayTime2, please wait...")
                p_absAverT_Arr = calcAverageArrayTime2(Pabs)
                # p_absAverT = CalcAverPolarisdForAllSocs(
                #     nSocs,P_aXSum_list,P_aYSum_list,P_aZSum_list,tAll,tIntern1)
                self.p_absAverT = p_absAverT_Arr
                print(f"At {self._numCylsInX=}, {self._drudeOmegaP=:.3e} --> {p_absAverT_Arr[-1]=:.3e}.")
                plt.plot(tIntern1a, p_absAverT_Arr)

                plt.title(
                    "Polarization vs time "
                    + f", l={self._ampLaserSoc}, wp={self._drudeOmegaP:.1E}, wa={self._omegaA},[{self._numCylsInX},{self._numCylsInY}]",
                    fontsize=10,
                )
                plt.grid(True)
                plt.legend(["Px", "Py", "Pz", "|P|", "|P|_averT"])  # legend denotes that what color
                plt.xlabel("t [time]")
                plt.ylabel(r"$P_{x,y,z}$")                

                if self._choiseOfRegime in self._accepted_strings:
                    fn = "Polar_" + self._fName
                    filePath = ChangeFileName(fn)
                    plt.savefig(filePath)
                    print(f"Saved: {filePath}")
                plt.show()
            if 1:  #  plot i
                iabs = np.sqrt(
                    np.array(i_axListPlt) ** 2
                    + np.array(i_ayListPlt) ** 2
                    + np.array(i_azListPlt) ** 2
                )
                self._i_aXArray = i_axListPlt
                self._i_aYArray = i_ayListPlt
                self._i_aZArray = i_azListPlt
                plt.plot(
                    tIntern1a,
                    i_axListPlt,
                    tIntern1a,
                    i_ayListPlt,
                    tIntern1a,
                    i_azListPlt,
                )
                plt.plot(tIntern1a, iabs)
                #plt.plot(tIntern1a, np.sqrt(calcAverageArrayTime2(iabs)))
                print("Calc.calcAverageArrayTime2, please wait...")
                i_absAverT_arr = calcAverageArrayTime2(iabs)
                print(f"At {self._numCylsInX=}, {self._drudeOmegaP=:.3e} --> {i_absAverT_arr[-1]=:.3e}.")
                self._i_absAverT = i_absAverT_arr
                plt.plot(tIntern1a, i_absAverT_arr)

                #iAbsAverTime = calcAverage(iabs)

                plt.title(
                    "PhotoCurrVsTime"
                    + f", l={self._ampLaserSoc}, wp={self._drudeOmegaP:.1E}, wa={self._omegaA},[{self._numCylsInX},{self._numCylsInY}]", fontsize = 10
                )  # +nameSourse.replace('aa',''))  # giving a title to my graph
                plt.grid(True)
                plt.legend(["ix", "iy", "iz", "|i|", "averT_|i|"])  # legend denotes that what color
                plt.xlabel("t [time]")
                plt.ylabel(r"$i_{x,y,z}$")
                if self._choiseOfRegime in self._accepted_strings:
                    fn = "Curr_" + self._fName
                    filePath = ChangeFileName(fn)
                    plt.savefig(filePath)
                    print(f"Saved: {filePath}")
                plt.show()
                # plot 3x1
                self._list_JqpTotalAver = JqpTotalAver_List
                if 1:                                        
                    Plot_3x1(tIntern1a, N1ListPlt, r"(a) $N_1$", N2ListPlt, r"(b) $N_2$"
                              , tIntern1b, JqpTotalAver_List
                              , r"(c) $\langle J \rangle_T$" # at $\omega_p$" #+f"={self._drudeOmegaP/1e12:.2f}[THz]"
                              , tIntern1a, p_absAverT_Arr,  r"(d) $\langle P \rangle_T$"
                              , tIntern1a, i_absAverT_arr,  r"(e) $\langle i_p \rangle_T$"
                              , "t [time] (" + f"{self._numCylsInX}x{self._numCylsInX} at"+r" $\omega_p$"+f"={self._drudeOmegaP/1e12:.3f}[THz])")                    
                    
                    if self._choiseOfRegime in self._accepted_strings:
                        fn = "PopulsAndOther_" + self._fName
                        filePath = ChangeFileName(fn)
                        plt.savefig(filePath)
                        print(f"Saved: {filePath}")
                    plt.show()
                    

            isShowScroll3DBeforeRun = False
            # isShowScroll3DBeforeRun = True
            # if isShowScroll3DBeforeRun == True:
            #     print(f"ShowScroll3DBeforeRun={isShowScroll3DBeforeRun}")
            #     self.ShowScroll3D(grid, infoGeneral2D, geom)
            isFFT = False
            # isFFT = True
            if isFFT == True:  # plot FFT
                # CalcFFT2(N1, tStepODE, P_aXArr, tIntern1, f"w_a={omegaA}, lf={self._ampLaserSoc}")
                # CalcFFT2(N1, tStepODE, P_aX, tIntern1, f"w_a={omegaA}, lf={self._ampLaserSoc}") #OK
                N1Array = N1ListPlt
                P_aXArray = P_axListPlt  # P_aX_listOfLists [nnJ][0][:nn700]
                (self._xf, self._yfN1, self._yfP_aX) = CalcFFT2(
                    N1Array,
                    tStepODE,
                    P_aXArray,
                    tIntern1a,
                    IntensTotList,
                    t2List,  # debug, must be step dt2=1
                    f"w_a={omegaA}, lf={self._ampLaserSoc}, wp={self._drudeOmegaP:.1E}",
                    self._choiseOfRegime in self._accepted_strings,
                    self._fName,
                )
            # endregion

            # - - - - - - - Start FDTD for all socs in the grid
            ColorPrintR("\nDone FDTD simulation.")
            # self.CalcCurrentInCNT(t2List, self._drudeGammaE, self._FieldEnerTotList) #FieldEzTotList)

            # grid.run(tFin, progress_bar=False) # already was done as grid.step()

            Ex = grid.E[:, :, :, 0]
            Ey = grid.E[:, :, :, 1]
            Ez = grid.E[:, :, :, 2]
            # Hx = gridLoc.H[:, :, :, 0]; Hy = gridLoc.H[:, :, :, 1]; Hz = gridLoc.H[:, :, :, 2];
            (ipr, L_loc) = CalcIPR1(Ex, Ey, Ez)
            ColorPrintY(
                f"\nIPR = {ipr:.3}, L_loc = {L_loc:.3}, omegaP = {self._drudeOmegaP:.3}\n"
            )
            print("Visualization:")
            fig, axes = plt.subplots(2, 3, squeeze=False)
        # endregion
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - -        
        gridEner = bd.sum(grid.E**2 + grid.H**2, -1)  # field energy
        print(
            f"Before Run --> gridEner: max={np.max(gridEner):.4g}, min={np.min(gridEner):.4g}"
        )

        #!!grid.run(tFin, progress_bar=True)

        gridEner = bd.sum(grid.E**2 + grid.H**2, -1)
        print(
            f"After Run --> gridEner: max={np.max(gridEner):.4g}, min={np.min(gridEner):.4g}"
        )
        # endregion

        if 1:  # Visualization 3D
            ColorPrintG("Visualization 3D:")
            # fig, axes = plt.subplots(2, 3, squeeze=False)
            titles = ["Ex: xy", "Ey: xy", "Ez: xy", "Hx: xy", "Hy: xy", "Hz: xy"]
            if grid.Nz > 1:
                zBgn = self._zBgn
            else:
                zBgn = 0
            print(f"zBgn={zBgn}")
            fields = bd.stack(
                [
                    grid.E[:, :, zBgn, 0],
                    grid.E[:, :, zBgn, 1],
                    grid.E[:, :, zBgn, 2],
                    grid.H[:, :, zBgn, 0],
                    grid.H[:, :, zBgn, 1],
                    grid.H[:, :, zBgn, 2],
                ]
            )

            if 1:
                Ex = grid.E[:, :, :, 0]
                Ey = grid.E[:, :, :, 1]
                Ez = grid.E[:, :, :, 2]
                Hx = grid.H[:, :, :, 0]
                Hy = grid.H[:, :, :, 1]
                Hz = grid.H[:, :, :, 2]

                self._hx = Hx #for NF
                self._hy = Hy
                self._ez = Ez
            #region plot  fields 3x2
            if 1:  #
                import matplotlib.pyplot as plt1

                fig, axes1 = plt1.subplots(2, 3, squeeze=False)
                m = max(abs(fields.min().item()), abs(fields.max().item()))
                fieldZ = []
                ii = 0
                for ax, field, title in zip(axes1.ravel(), fields, titles):
                    #ax.set_axis_off() #!ok bgn
                    ax.set_title(title)
                    # ax.imshow(bd.numpy(field), vmin=-m, vmax=m, cmap="RdBu")
                    fildPlot2D = field
                    if ii == 3:
                        fieldZ = bd.numpy(fildPlot2D)
                    ii += 1
                    # fildPlot=np.log(np.abs(field))
                    ax.imshow(bd.numpy(fildPlot2D), vmin=-m, vmax=m, cmap="hsv")
                # plt1.show()
            
            # plt.tight_layout()
            # plt.show()
            # endregion

        # if 1 : #Scroll 3D
        #     self.ShowScroll3D(grid, infoGeneral2D, geom)

        

        ColorPrintY("Visualize the optical energy inside the grid:")
        plt.figure()
        plt.title(
            #infoGeneral2D + f",gm{geom},$\omega_p$={self._drudeOmegaP:.1E}", fontsize=12
            #infoGeneral2D + f",gm{geom},w_p={self._drudeOmegaP:.1E}", fontsize=12
            infoGeneral2D + f",w_p={self._drudeOmegaP:.1E},[{self._numCylsInX},{self._numCylsInY}]", fontsize=10
        )
        plt.grid(True)
        # grid.visualize(z=zBgn, cmap="nipy_spectral_r",)
        grid.visualize(z=zBgn, cmap="nipy_spectral_r", show=False)
        # grid.visualize(cmap="nipy_spectral_r", show = False) #bgn debug
        cbar = plt.colorbar(shrink=0.56)
        cbar.ax.tick_params(labelsize=9)
        if self._choiseOfRegime in self._accepted_strings:
            fn = "OptEner_" + self._fName  # +".png"
            filePath = ChangeFileName(fn)
            plt.savefig(filePath)
            print(f"Saved: {filePath}")
        
        #isTSP3D = True
        isTSP3D = False
        if isTSP3D == True: # and nPointSocs>3:  
            if len(grid.sources)>3:           
                        xPlot,yPlot,_ = CalcTspSoc_all(grid.sources, NSocsOutCyls)
                        plt.plot(yPlot,xPlot,"--k", linewidth=2)
        else:
                   ColorPrintY("TSP was not calculated!")  
        plt.show()

        if 1:
            self.ShowNearFar()

        # self.ShowStiched_inverse_permittivity( grid, 'En.inv.perm.'+infoGeneral2D+f',gm{geom},$\omega_p$={self._drudeOmegaP:.1E}')
        self.ShowStiched_permittivity(
            grid,
            "En.perm."
            + infoGeneral2D
            #+ f",gm{geom},$\omega_p$={self._drudeOmegaP:.1E}",
            #+ f",gm{geom},w_p={self._drudeOmegaP:.1E}",
            + f",w_p={self._drudeOmegaP:.1E}",
        )


        if isShowVisual == True:
                grid.save_data()  # saving detector readings   
                print("grid.save_data() --> Done3") 
                df = np.load(os.path.join(simfolder, "detector_readings.npz"))
                print("np.load(os.path.join(simfolder... --> Done3")

                print("fdtd.dB_map_2D(df --> Start3") 
                #fdtd.dB_map_2D(df["detector (E)"])
                import warnings; warnings.filterwarnings("ignore") # TODO: fix plot_detection to prevent warnings
                dB_map_2D_1(df["detector (E)"], ttl=infoGeneral2D+f", w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}"
                            +f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]")
                print("fdtd.dB_map_2D(df --> Done3") 

                print("plt Show wait --> wait3...") 
                plt.show() 
                print("show fdtd.dB_map_2D(df --> Done3") 

        #print("\n--->\n" + self.ToString() + "<---\n")
        print("\n- Done. Time %.3s sec. ---" % (time.time() - start_time))
        if self._isSaveMLab == True:
            self.SaveToMLab(infoFName=self._fNameClass + "FromMain2D")
        ColorPrintM("\n\tFinish -2D.\n- - - - - - - - - - - - - - - -\n")
    # - end MainClassCalcFDTD - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    # - ShowStiched_inverse_permittivity - - - - - - - - - - - - - - - - - - - - - - -
    def ShowStiched_inverse_permittivity(self, grid, info):
        stiched_inverse_permittivity = grid.inverse_permittivity.copy()
        for obj in grid.objects:
            stiched_inverse_permittivity[obj.x, obj.y, obj.z] = obj.inverse_permittivity
        mm = self._pmlBgn * self._mmValue
        # mm = 0 #!!
        nn = grid.Nx  # extract comp domain
        stiched_inverse_permittivity0 = stiched_inverse_permittivity[
            0 + mm : nn - mm, 0 + mm : nn - mm, 0 + mm : nn - mm
        ]

        stiched_inverse_permittivity0 = stiched_inverse_permittivity0[:, :, :, 0]
        ScrollArray3D(stiched_inverse_permittivity0, info, False, "temp")
    # - ShowStiched_permittivityNew - - - - - - - - - - - - - - - - - - - - - - -
    def ShowStiched_permittivity(self, grid, info):
        print("Entering ShowStiched_permittivity")
        stiched_inverse_permittivity = grid.inverse_permittivity.copy()
        stiched_permittivity = (
            1.0 / stiched_inverse_permittivity
        )  # may be inifin in pml area
        # grid.inverse_permittivity.copy()
        # stiched_permittivity = np.zeros_like(grid.inverse_permittivity)
        for obj in grid.objects:
            stiched_permittivity[obj.x, obj.y, obj.z] = 1.0 / obj.inverse_permittivity
        mm = self._pmlBgn * self._mmValue
        # mm = 0 #!!
        nn = grid.Nx  # extract comp domain
        # exclude pml domain
        stiched_permittivity2D = stiched_permittivity[
            0 + mm : nn - mm, 0 + mm : nn - mm, 0 + mm : nn - mm
        ]

        stiched_permittivity2D = stiched_permittivity2D[
            :, :, :, 0
        ]  # agreed array structure to plot
        stiched_permittivity2D_1 = stiched_permittivity2D[:, :, 0]
        Plot3D_1(
            stiched_permittivity2D_1,
            info="Plot3D_1 stiched_permittivity2D",
            hasShowNow=True,
        )
        ScrollArray3D(
            arr3D=stiched_permittivity2D, info=info, savePlot=False, fName="temp"
        )
        print("Leaving ShowStiched_permittivity")
        return stiched_permittivity2D_1
    # - - - - - - - - ModifyAmplOfSocs - - - - - - - - - - - - - - - -
    def ModifyAmplOfSocs(self, grid, periodTime, socCurrentPowerList, freq):
        nSocs = len(grid.sources)
        # soc0= grid.sources[0]
        # period = soc0.period
        # periodTime = period
        isPointSoc = True
        for j1 in range(0, nSocs):
            xx, yy, zz = grid.sources[j1].x, grid.sources[j1].y, grid.sources[j1].z

            newSource = fdtd.PointSource(
                period=periodTime, amplitude=socCurrentPowerList[j1], pulse = not isPointSoc
            )
            newSource.frequency = freq
            grid[
                xx, yy, zz
            ] = newSource  # insert new point source (with new parameters) in the same place (in tail of list)
            ###printListOfSocs(grid, 'After change')
        # end- - - - - - - for j1
        for j1 in range(
            0, nSocs
        ):  # remove old (no-updated) sources which are in the begin after inserting new sources
            grid.sources.pop(0)
        # printListOfSocs(grid, 'Final')
        return grid
    # - - - - - - - - - CalcPoynting- - - - - - - - -
    def CalcPoynting(self, x, y, z):
        shpE = np.shape(self._ex)
        if z < shpE[2]:
            E = [self._ex[x, y, z], self._ey[x, y, z], self._ez[x, y, z]]
            H = [self._hx[x, y, z], self._hy[x, y, z], self._hz[x, y, z]]
            poyntg = VectCross(E, H)  # [E x H]
        else:
            poyntg = [0.0, 0.0, 0.0]
        # for (int i = 0; i < 3; i++) pntg[i] *= c00; // c*[E x H]
        return poyntg  # CalcPoynting
    # - - - - - - - - CalcTotalPoyntVectorInSurface - - - - - - - - - -
    def CalcTotalPoyntVectorInSurfaceNew(self, m, ch):
        # [nx,ny,nz] = np.shape(self._ex)[0]#.GetLength(0)
        nShp = np.shape(self._ex)  # .GetLength(0)
        # print(f'Entering CalcTotalPoyntVectorInSurface, n={n}')
        PntTotal = [0, 0, 0]
        nMax = np.max(nShp)
        nMin = np.min(nShp)
        # n2 = np.min(nShp[2])
        for u in range(nMax):
            for v in range(nMin):
                if ch == "x":
                    PntLoc = self.CalcPoynting(m, u, v)
                elif ch == "y":
                    PntLoc = self.CalcPoynting(u, m, v)
                elif ch == "z":
                    PntLoc = self.CalcPoynting(u, v, m)  # switch
                for i in range(0, 3):  # accomulate P_loc over all (u,v) plane in P_tot
                    PntTotal[i] += PntLoc[i]
        Intens = np.sqrt(
            (PntTotal[0]) ** 2 + (PntTotal[1]) ** 2 + (PntTotal[2]) ** 2
        ) / (nMax * nMin)
        # print(f'Leaving CalcTotalPoyntVectorInSurface, Intens={Intens}.')
        return (PntTotal, Intens)  # CalcTotalPoyntVectorInSurface
    # - - - - - - - - CalcTotalPoyntVectorInSurface - - - - - - - - - -
    def CalcTotalPoyntVectorInSurface(self, m, ch):
        n0 = np.shape(self._ex)[0] - 0  # .GetLength(0)
        n1 = np.shape(self._ex)[1] - 0  # .GetLength(0)
        # print(f'Entering CalcTotalPoyntVectorInSurface, n={n}')
        PntTotal = [0, 0, 0]

        for u in range(n0):
            for v in range(n1):
                if ch == "x":
                    PntLoc = self.CalcPoynting(m, u, v)
                elif ch == "y":
                    PntLoc = self.CalcPoynting(u, m, v)
                elif ch == "z":
                    PntLoc = self.CalcPoynting(u, v, m)  # switch
                for i in range(0, 3):  # accomulate P_loc over all (u,v) plane in P_tot
                    PntTotal[i] += PntLoc[i]
        Intens = np.sqrt(
            (PntTotal[0]) ** 2 + (PntTotal[1]) ** 2 + (PntTotal[2]) ** 2
        ) / (n0 * n1)
        # print(f'Leaving CalcTotalPoyntVectorInSurface, Intens={Intens}.')
        return (PntTotal, Intens)  # CalcTotalPoyntVectorInSurface
    # - - - - - - - - CalcSurfaceIntensTotal - - - - - - - - - -
    def CalcSurfaceIntensTotal(self):
        n = np.shape(self._ex)[0]  # .GetLength(0)
        # print(f'Entering CalcSurfaceIntensTotal, n={n}')

        if 1:  # _hasToCalcPoyntXL:
            PntTotal, IntensXn = self.CalcTotalPoyntVectorInSurface(n - 1, "x")
        if 1:  # _hasToCalcPoyntX0:
            PntTotal, IntensX0 = self.CalcTotalPoyntVectorInSurface(1, "x")
        if 1:  # _hasToCalcPoyntYL:
            PntTotal, IntensYn = self.CalcTotalPoyntVectorInSurface(n - 1, "y")
        if 1:  # _hasToCalcPoyntY0:
            PntTotal, IntensY0 = self.CalcTotalPoyntVectorInSurface(1, "y")
        if 1:  # _hasToCalcPoyntZL:
            PntTotal, IntensZn = self.CalcTotalPoyntVectorInSurface(n - 1, "z")
        if 1:  # _hasToCalcPoyntZ0:
            PntTotal, IntensZ0 = self.CalcTotalPoyntVectorInSurface(1, "z")
        IntensX = IntensX0 + IntensXn
        IntensY = IntensY0 + IntensYn
        IntensZ = IntensZ0 + IntensZn
        IntensTot = IntensX + IntensY + IntensZ  # CalcSurfaceIntensTotal
        # print('Leaving CalcSurfaceIntensTotal.')
        return (IntensTot, IntensX, IntensY, IntensZ)
    # - - - - - - - - CalcSurfaceAverIntensTotal - - - - - - - - - -
    def CalcSurfaceAverIntensTotal(self, t):
        (IntensTot, IntensX, IntensY, IntensZ) = self.CalcSurfaceIntensTotal()
        self._intensTot0 += IntensTot  # accumulating:
        self._intensTotX += IntensX
        self._intensTotY += IntensY
        self._intensTotZ += IntensZ
        IntensAverTot0 = self._intensTot0
        IntensAverX = self._intensTotX
        IntensAverY = self._intensTotY
        IntensAverZ = self._intensTotZ
        if t > 0:  # calc average values
            IntensAverTot0 /= t
            IntensAverX /= t
            IntensAverY /= t
            IntensAverZ /= t  # CalcSurfaceAverIntensTotal
        return [IntensAverTot0, IntensAverX, IntensAverY, IntensAverZ]
    # - - - - - - - - __str__ - - - - - - - - - - - - - - - -
    def __str__(self):
        return self.ToString()
    # - - - - - - - - To String - - - - - - - - - - - - - - - -
    def ToString(self):
        sOut = self.__dict__
        return f'{sOut}'
    # - - - - - SaveToMLab - - - -
    def SaveToMLab(self, infoFName: str):
        pathInfo = "C:/tmp/"
        # fName = "MyFile"+infoFName+".mat"
        fName = "File_" + infoFName + "D.mat"
        fName = pathInfo + fName
        mdict = {
            "LengthScale": self._LengthScale,
            "indRefr": self._indRefr,
            "sizeXYBgn": self._sizeBgn,
            "shiftCNT": self._iShiftCNT,
            "hCyl": self._hCyl,
            "ampPlaneSoc": self._ampPlaneSoc,
            "drudeSigmaE": self._drudeSigmaE,
            "drudeGammaE": self._drudeGammaE,
            "drudeOmegaP": self._drudeOmegaP,
            "iStepC": self._iStepC,
            "jStepC": self._jStepC,
            "drudeOmegaPh": self._drudeOmegaPh,
            "seed": self._seed,
            "tFin": self._tFin,
            "randRegime": self._randRegim,
            "zBgn": self._zBgn,
            "cylsX": self._numCylsInX,
            "cylsY": self._numCylsInY,
            "dim": self._dim,
            "NSoc": self._NSoc,
            "Nz": self._Nz,
            "width": self._width,
            "tOff": self._tOff,
            "animFld": self.animFld,
            "wlengthSoc": self._wlengthSoc,
            "debug": self._isDebug,
            "saveMLab": self._isSaveMLab,
            "laserFact": self._ampLaserSoc,
            "tIntern1": self._tIntern1,
            "N0List": self._N0List,
            "N1List": self._N1List,
            "N2List": self._N2List,
            "N3List": self._N3List,
            "t2List": self._t2,
            "IntensTotList": self._IntensTotList,
            "IntensAverTotList": self._IntensAverTotList,
            "EE1": self._EE1,
            "FieldEnerTotList": self._FieldEnerTotList,
            "FieldEnerAverTotList": self._FieldEnerAverTotList,
            "listOmegaP": self._listOmegaP,
            "listIPR": self._listIPR,
            "list_JqpTotal": self._list_JqpTotal,
            "list_JqpTotalAver": self._list_JqpTotalAver,
            "listCorrAllwpIJ": self.listCorrAllwpIJ,
            "list_gridEnerTotal2_List": self._list_gridEnerTotal2_List, 
            "diffsAllWpCorrs": self.diffsAllWpCorrs,            
            "istLocalis": self._listLocalis,
            "t2ListList": self._t2ListList,
            "IntensTotListList": self._IntensTotListList,  
            "omegaA": self._omegaA,
            "i_aX": self._i_aXArray,
            "i_aY": self._i_aYArray,
            "i_aZ": self._i_aZArray,
            "i_absAverT": self._i_absAverT,
            "P_aX": self._P_aXArray,
            "P_aY": self._P_aYArray,
            "P_aZ": self._P_aZArray,
            "fieldInCenter": self._fieldInCenter,
            "xf": self._xf,
            "yfN1": self._yfN1,
            "yfP_aX": self._yfP_aX,
            "PlotPopulForAllSocs": self._PlotPopulForAllSocs,
            "PlotPolarisdForAllSocs": self._PlotPolarisdForAllSocs,
            "PlotPhotCurrForAllSocs": self._PlotPhotCurrForAllSocs,
            "Filtered_arrList": self._filtered_arrList,
            "NSocsOutCyls": self._NSocsOutCyls,
            "p_absAverT": self.p_absAverT,
            "i_absAverT": self._i_absAverT
        }
        # os.path.splitext("/path/to/some/file.dat")[0] ---> /path/to/some/file
        fName = os.path.splitext(fName)[0]  # without extention
        fName = ChangeFileName(fName, exten=".mat")
        scipy.io.savemat(fName, mdict)
        ColorPrintR("Saved: " + fName)
    # - - - - - - - - - - - - - - CalcCurrentInCNT- - - - - - - - - - - - - - - - - -
    def CalcCurrentInCNT(
        self, ts, gamma, FieldList
    ):  # , tMax, nPoints, gamma, listField3D):
        print("Entering CalcCurrentInCNT")
        # tMax=10
        # nPoints=200
        # ts = np.linspace(0, tMax, nPoints)
        # ts=int(ts)
        # space between timesteps = 1/200
        # gamma = self._ga
        gt = np.exp(-ts * gamma)
        # ut = np.ones_like(ts) #<--- field (x,y,z,t) I+gam*I=b*E ==> It = Intergral[_0^t] gt(t-t')*b*E(t')*dt'
        ts = [int(a) for a in ts]
        dt = int(ts[1])
        # fld=[]
        # #fld = FieldEzTotList[ts]
        # fld = FieldEzTotList
        ut = FieldList  # fld[1][1][1]
        # plt.plot(ts, ut, ts, gt)
        # plt.ylim(ymax=1.1)
        # plt.show()

        full_convolution = np.convolve(gt, ut)
        # plt.plot(full_convolution)
        # plt.title(f"full_convolution, {tMax=}, {nPoints=}, {dt=:.3f}")
        # plt.show()

        # To get the correct integral
        # and just the first part, we can do this:
        yt = full_convolution[: len(ts)] * dt

        plt.plot(ts, yt)  # <--- correct result
        # plt.plot(ts, 1-np.exp(-ts)) # <--- correct integral

        plt.title(
            f"correct integral and just the first part, tmax={np.max(ts)}, {dt=:.3f},[{self._numCylsInX},{self._numCylsInY}]", fontsize = 10
        )
        plt.show()
        print("Leaving CalcCurrentInCNT")
    # - PlotPermittivityInPlane - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    def PlotPermittivityInPlane(self):
        ColorPrintM("Entering PlotPermittivityInPlane...")
        LengthScale = self._LengthScale
        
        lenObj = self._diamExt
        indRefr = self._indRefr

        sizeXYBgn = self._sizeBgn
        Nsize = int(sizeXYBgn)  # 100

        Nz = 1 #self._sizeNz        
            
        gridLoc = fdtd.Grid(
                (Nsize, Nsize, Nz),  # 3D!
                # grid_spacing=0.05 * WAVELENGTH,
                grid_spacing=0.1 * LengthScale,
                permittivity=1.0,
                permeability=1.0,
            )  # gridLoc

        # boundaries
        pmlWidth = self._pmlBgn
        if gridLoc.Nz > 1:
                gridLoc = CreatePML3D(gridLoc, pmlWidth)  # ---> grid
        else:
                gridLoc = CreatePML2D(gridLoc, pmlWidth)  # ---> grid
        lenObj = self._diamExt  # 10 + 5 #!!debug
        info = "info -->>"
        (gridLoc, infoGeneral2D) = self.CreateWalledCylinders(
                gridLoc, lenObj, indRefr, info, isDrude=True)
            
        self.ShowStiched_permittivity(gridLoc, info)
        return
    # - - - - - - - calcFun- - - - - - - - - - - - - -
    def calcFun3(self, kPars, k):
        ln = len(kPars)
        y1 = [i for i in range(ln)] 
        y2 = [i for i in range(ln)]
        y3 = [i for i in range(ln)]
        return y1,y2,y3   
    # - - - - - - - calcFun- - - - - - - - - - - - - -
    def calcFun(self, omegas, k):
        #SimpleCalcJqp(self, omegaP=0.0, isShowPermitt=False, omegaP_ref=0.0):
        #return [JqpTotal, JqpTotalAver, diffsAllWpCorrs2]
        
        # ux=[]
        # xx = self.xx
        # for jx in range(len(xx)):
        #         x = xx[jx] # arg of fun                
        #         a = kPars[k] # parametr of fun
        #         ux.append(fun(a,0.4, 0.8,x))   
        #print(f"{omegas[k]=}")    
        JqpTotal, JqpTotalAver, diffsAllWpCorrs2 = self.SimpleCalcJqp(omegaP=omegas[k], isShowPermitt=False, omegaP_ref=0.0)   
        #diffsAllWpCorrs2 =0.1 #debug        
        #y1,y2,y3 = self.calcFun3(omegas, k)        
        return JqpTotal, JqpTotalAver , diffsAllWpCorrs2
        #return omegas,omegas,omegas
# - - - - - - - long_worker2D- - - - - - - - - - - - - -#- - -         
    def long_worker2D(self,omegas):
        #print(f"long_worker thread running for {omegas} -->")        
        max_workers = 5 #self.max_workers 
        print(f"Entering long_worker2D for {max_workers=} threads:")
        tSleep = 1e-8 #self.tSleep
        print(f"Progress bars/threads {max_workers=}, {tSleep=:.1e}, data {len(omegas)=}, please wait...")                
        
        kpars = omegas
        #xx = self._tIntern1 #self.xx
        xx = np.arange(0, self._tFin, 1)  
        #tSleep = 1e-6 #self.tSleep        
        n11=3
        layout = [
            [sg.Text(' 0%',key='TxtK'),sg.ProgressBar(len(omegas)-1, orientation='h', size=(20, 20-n11), key='progrBarK')],
            [sg.Text(' 0%',key='TxtX'),sg.ProgressBar(len(xx)-1, orientation='h', size=(20, 20-n11), key='progrBarX')],              
            [sg.Button('Cancel')]]
        winProgrBarPanel = sg.Window('Progr.Bars at long task:', layout)
    
        progress_barK = winProgrBarPanel['progrBarK']
        progress_barX = winProgrBarPanel['progrBarX']
        txtK = winProgrBarPanel['TxtK']; txtX = winProgrBarPanel['TxtX']            
        
        lenK = len(omegas) 
        lenX = len(xx)
        res = []   
        for k in range(lenK):
            event, values = winProgrBarPanel.read(timeout=100)      
            #thread.setDaemon(True)      
            #event, values = winProgrBarPanel.read()      
            # winProgrBarPanel.close() 
            # del winProgrBarPanel      
            if event == 'Cancel': break

            #time.sleep(tSleep)
            progress_barK.update_bar(k)            

            for j in range(len(xx)):
                progress_barX.update_bar(j)                
                #time.sleep(tSleep)
                
                ree = self.calcFun(kpars,k); 
                #ree = self.SimpleCalcJqp(omegaP=0.0, isShowPermitt=False, omegaP_ref=0.0):
                if 1: #j>0:
                    txtX.update(f"{int((j+0)*100/lenX)}%")          
        
            res.append(ree)
            if 1: #k>0:
                txtK.update(f"{int((k+1)*100/lenK)}%")
            # event, values = winProgrBarPanel.read(timeout=100)            
            # if event == 'Cancel': break    


        winProgrBarPanel.close()         
        #print(f"{cc_reset}")   
        print(f"Leaving long_worker2D.")
        return res 

     # - SimpleCalcJqp - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    # - - - - - - - SimpleCalcJqp- - - - - - - - - - - - - -#- - - 
    def SimpleCalcJqp(self, omegaP=0.0, isShowPermitt=False, omegaP_ref=0.0):
        whatCalc = self.whatCalc
        ColorPrintM(f"Entering SimpleCalcJqp for {whatCalc=}...")
        #ColorPrintM("Entering SimpleCalcJqp...")
        LengthScale = self._LengthScale
        SPEED_LIGHT: float = 299_792_458.0  # [m/s] speed of light
        periodTime = LengthScale / SPEED_LIGHT
        tFin = self._tFin
        lenObj = self._diamExt
        indRefr = self._indRefr

        sizeXYBgn = self._sizeBgn
        Nsize = int(sizeXYBgn)  # 100

        NSoc = self._NSoc  # 150*0 # soucers
        # periodSoc=self._wlengthSoc/3e8
        periodSoc = (
            self._wlengthSoc * self._LengthScale / SPEED_LIGHT
        )  # lambda/c, k=omega/c, lambda=2pi/k, 2pi*k=1/lambda=2pi*omega/c = f/c, c/lambda=f; T=1/f=lambda/c
        ColorPrintY("Generate sources...")
        seed0 = int(self._seed * 1)

        # region yParams
        yParams = np.zeros((22 - 4))
        yParams[0] = gammaA = 3e-1
        yParams[1] = omegaA = self._omegaA  # 10+50
        yParams[2] = zetaA = 2.96
        yParams[3] = gammaB = 4.67
        yParams[4] = omegaB = 18.4
        yParams[5] = zetaB = 96
        yParams[6] = gammaE = gammaA
        yParams[7] = omegaE = omegaA
        yParams[8] = zetaE = zetaA
        yParams[9] = gammaH = gammaB
        yParams[10] = omegaH = omegaB
        yParams[11] = zetaH = zetaB
        yParams[12] = tau32 = 1
        yParams[13] = tau30 = 1
        yParams[14] = tau21 = 50  # /5
        yParams[15] = tau10 = 5

        yParams[16] = twoLvlCoeff = 0
        yParams[17] = timeRandPhase0 = 0
        # endregion
        
        listJQP = []
        listJQP_aver = []
        listOmegaP = []
        diffsAllWpCorrs2 = []
        listCorrAllwpIJ = []
        
        if 1:
            ColorPrintY(f"Use omega_p={omegaP:0.1E}")
            gridLoc = fdtd.Grid(
                (Nsize, Nsize, 1),
                # grid_spacing=0.05 * WAVELENGTH,
                grid_spacing=0.1 * LengthScale,
                permittivity=1.0,
                permeability=1.0,
            )  # gridLoc

            # boundaries
            pmlWidth = self._pmlBgn
            if gridLoc.Nz > 1:
                gridLoc = CreatePML3D(gridLoc, pmlWidth)  # ---> grid                
                ColorPrintR("\t\tError SimpleCalcJqp uses CreatePML3D")
            else:
                gridLoc = CreatePML2D(gridLoc, pmlWidth)  # ---> grid
            self._drudeOmegaP = omegaP
            listOmegaP.append(omegaP)
            lenObj = self._diamExt  # 10 + 5 #!!debug
            # ii0=7; ii1=ii0+lenObj; iStep=15
            # jj0=7; jj1=jj0+lenObj; jStep=15
            info = "info"
            (gridLoc, _) = self.CreateWalledCylinders(
                gridLoc, lenObj, indRefr, info, isDrude=True
            )

            if isShowPermitt == True:
                self.ShowStiched_permittivity(gridLoc, info)
                return
            # keep only external (to CNT) sources:
            if NSoc == 2:
                (gridLoc, NSoc, NSocsOutCyls) = GenerateTwoQD(
                    NSouce=NSoc,
                    grid=gridLoc,
                    periodSoc=periodSoc,
                    seed=seed0,
                    ampls=[self._ampl1, self._ampl2],
                )
            else:

                if self._usePeriodicSocs == True:                    
                    periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT
                    (gridLoc, NSocsOutCyls, arrNodesX, arrNodesY) = InsertPeriodicSocsInGrid(grid = gridLoc, isShowSocs=False
                                , periodSoc=periodSoc,spaceStep = gridLoc.grid_spacing, numCylsInX=self._numCylsInX                                 
                                , numCylsInY=self._numCylsInY, disp=int(self._iStepC), gamMC=0.91)
                            

                
                # if self.__useSocsInCyls == False:
                #     ColorPrintC("Use GenerateCicleSocs2D")
                #     (grid, NSoc, NSocsOutCyls) = GenerateRandomSocs2D(
                #         NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                # )
                # else:
                #    ColorPrintM("\tUse GenerateCicleSocs2D")
                #    [grid, NSoc, NSocsOutCyls] = GenerateCicleSocs2D( #circ socs$
                #         NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT, disp=50, rXY=25
                #     )    
                if self._useRandSocs == True:
                    (gridLoc, NSoc, NSocsOutCyls) = GenerateRandomSocs2D(
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                )
                if self._useCassiniSocs == True:
                    if len(self.strGeomSocInfoArr) > 2:
                       a0 = float(self.strGeomSocInfoArr[2])
                    else:
                       a0=10   

                    [gridLoc, NSoc, NSocsOutCyls] = GenerateCicleSocs2D( #circ socs
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT+00 \
                            , disp=50+0, radXY=self.GeomSocsPar, regimSocs="Cassini", scaleInXY=a0
                    )    
                 
            print(f"At t=0 at {whatCalc=} the number of outCyl sources={len(gridLoc.sources)}.")
            NSoc = NSocsOutCyls
            self._NSocsOutCyls = NSocsOutCyls

            if self._drudeOmegaP == 0.0:
                print(f"Initialized NSocsOutCyls={self._NSocsOutCyls}")
                return

            # print(gridLoc)
            #equation4lvl = Equation4lvl(yParams)  # calc.population N0...N3
            widthExtPump = self.widthExtPump            
            equation4lvl = Equation4lvl(yParams, widthPump0=widthExtPump)  # calc.population N0...N3
            # print(equation4lvl.ToString())
            if 1:
                JqpTotal_List = []
                JqpTotalAver_List = []
            # region yInit
            yInitArray = np.zeros((16, NSoc))

            yInitArray[0, 0] = 0.00001  # = P_aX
            yInitArray[1, 0] = 0  # = i_aX
            yInitArray[2, 0] = 0.00001  # = P_aY
            yInitArray[3, 0] = 0  # = i_aY
            yInitArray[4, 0] = 0.00001  # = P_aZ
            yInitArray[5, 0] = 0  # = i_aZ
            yInitArray[6, 0] = 0.00001  # = P_bX
            yInitArray[7, 0] = 0  # = i_bX
            yInitArray[8, 0] = 0.00001  # = P_bY
            yInitArray[9, 0] = 0  # = i_bY
            yInitArray[10, 0] = 0.00001  # = P_bZ
            yInitArray[11, 0] = 0  # = i_bZ
            yInitArray[12, 0] = self._InitN0 #0.001  # = N0
            yInitArray[13, 0] = self._InitN1 #0.002  # = N1
            yInitArray[14, 0] = self._InitN2 #0.002  # = N2                
            yInitArray[15, 0] = self._InitN3 #0.001  # = N3 #debug

            if NSoc > 1:
                for ii in range(1, NSoc):
                    yInitArray[0, ii] = yInitArray[0, 0]  # = P_aX
                    yInitArray[1, ii] = yInitArray[1, 0]  # = i_aX
                    yInitArray[2, ii] = yInitArray[2, 0]  # = P_aY
                    yInitArray[3, ii] = yInitArray[3, 0]  # = i_aY
                    yInitArray[4, ii] = yInitArray[4, 0]  # = P_aZ
                    yInitArray[5, ii] = yInitArray[5, 0]  # = i_aZ
                    yInitArray[6, ii] = yInitArray[6, 0]  # = P_bX
                    yInitArray[7, ii] = yInitArray[7, 0]  # = i_bX
                    yInitArray[8, ii] = yInitArray[8, 0]  # = P_bY
                    yInitArray[9, ii] = yInitArray[9, 0]  # = i_bY
                    yInitArray[10, ii] = yInitArray[10, 0]  # = P_bZ
                    yInitArray[11, ii] = yInitArray[11, 0]  # = i_bZ
                    yInitArray[12, ii] = yInitArray[12, 0]  # = N0
                    yInitArray[13, ii] = yInitArray[13, 0]  # = N1
                    yInitArray[14, ii] = yInitArray[14, 0]  # = N2
                    yInitArray[15, ii] = yInitArray[15, 0]  # = N3
            # endregion

            print("Start Laser calculations:")
            
            tAll = range(1, tFin + 0)
            tInit = 0
            # IntensAverTotList = []; #IntensAverXArray=[]; IntensAverYArray=[]; IntensAverZArray=[];
            # IntensTotList = []; #socCurrentPowerList = []

            N0Curr_list = []
            N1Curr_list = []
            N2Curr_list = []
            N3Curr_list = []
            N0Sum_list = []
            N1Sum_list = []
            N2Sum_list = []
            N3Sum_list = []

            P_aXCurr_list = []
            P_aYCurr_list = []
            P_aZCurr_list = []
            i_aXCurr_list = []
            i_aYCurr_list = []
            i_aZCurr_list = []

            P_aXSum_list = []
            P_aYSum_list = []
            P_aZSum_list = []
            i_aXSum_list = []
            i_aYSum_list = []
            i_aZSum_list = []

            tFin_list = [0]
            soc0 = gridLoc.sources[0]
            periodSoc = soc0.period
            freqSoc0 = soc0.frequency

            for i, t in enumerate(tAll):
                gridLoc.step()  # !-->> that is grid.update_E();  grid.update_H(); grid.time_steps_passed += 1

                # socCurrentPowerList.clear()
                socCurrentPowerList = []
                t0 = tInit
                tFin = t
                tStepODE = 0.01
                print(                    
                    f"passed={gridLoc.time_steps_passed},t0={t0}->tFin={t},wP={self._drudeOmegaP:.3e}",
                    end="\r",
                )                

                tFin_list.append(t - 0)
                if len(tFin_list) > 3 - 2 + 0:
                    tFin_list.remove(tFin_list[0])

                    yInit = []
                    for j in range(0, NSoc):
                        xx, yy, zz = (
                            gridLoc.sources[j].x,
                            gridLoc.sources[j].y,
                            gridLoc.sources[j].z,
                        )  # get j-source [there are exactly nSocs sources!]
                        vectFieldInPosSoc = gridLoc.E[
                            xx, yy, zz
                        ]  # get field value in the position of j-source position

                        if (
                            np.isnan(vectFieldInPosSoc[0]) == True
                            or np.isnan(vectFieldInPosSoc[0]) == True
                            or np.isnan(vectFieldInPosSoc[0]) == True
                        ):
                            ColorPrintR(f"t={t}, vectFieldInPosSoc[0]={vectFieldInPosSoc[0]}")
                            vectFieldInPosSoc = [0.0, 0.0, 0.0]
                            ColorPrintY(str(vectFieldInPosSoc[0]))
                        # solution eq. for P,i,N vs tIntern at fixed E:
                        # print(f'Init ODE: t0={t0},tFin={tFin},yInit[14]={yInit[14]:.4},yInit[15]={yInit[15]:.4}')

                        # - ODE --->>
                        yInit[:] = yInitArray[:, j]
                        result_odeint = equation4lvl.MainEquation4lvl(
                            vectorE=vectFieldInPosSoc,
                            t0=t0,
                            tFin=tFin,
                            tStepODE=tStepODE,
                            yInit=yInit,
                        )  # use in ODE
                        # <<----

                        # used for all sources!
                        # get result ODE for current tFin:
                        N0, N1 = (
                            result_odeint[:, 12],
                            result_odeint[:, 13],
                        )  # get populations from ODE
                        N2, N3 = result_odeint[:, 14], result_odeint[:, 15]

                        P_aX = result_odeint[:, 0]
                        i_aX = result_odeint[:, 1]
                        P_aY = result_odeint[:, 2]
                        i_aY = result_odeint[:, 3]
                        P_aZ = result_odeint[:, 4]
                        i_aZ = result_odeint[:, 5]
                        P_bX = result_odeint[:, 6]
                        i_bX = result_odeint[:, 7]
                        P_bY = result_odeint[:, 8]
                        i_bY = result_odeint[:, 9]
                        P_bZ = result_odeint[:, 10]
                        i_bZ = result_odeint[:, 11]
                        # - - - accomulate current values to list
                        N0Curr_list = N0.tolist()
                        N1Curr_list = N1.tolist()
                        N2Curr_list = N2.tolist()
                        N3Curr_list = N3.tolist()
                        P_aXCurr_list = P_aX.tolist()
                        P_aYCurr_list = P_aY.tolist()
                        P_aZCurr_list = P_aZ.tolist()
                        i_aXCurr_list = i_aX.tolist()
                        i_aYCurr_list = i_aY.tolist()
                        i_aZCurr_list = i_aZ.tolist()

                        N0Sum_list.append(N0Curr_list)
                        N1Sum_list.append(N1Curr_list)
                        N2Sum_list.append(N2Curr_list)
                        N3Sum_list.append(N3Curr_list)

                        P_aXSum_list.append(P_aXCurr_list)
                        P_aYSum_list.append(P_aYCurr_list)
                        P_aZSum_list.append(P_aZCurr_list)

                        i_aXSum_list.append(i_aXCurr_list)
                        i_aYSum_list.append(i_aYCurr_list)
                        i_aZSum_list.append(i_aZCurr_list)

                        ampSocVect = np.zeros((3))
                        cosRand = 1
                        if 1:
                            ampSoc = self._ampLaserSoc
                            ampSocVect[0] = ampSoc * (i_aX[-1] + i_bX[-1]) * cosRand
                            # x-component  (dPax/dt+dPbx/dt)

                            ampSocVect[1] = ampSoc * (i_aY[-1] + i_bY[-1]) * cosRand
                            # y-component  (dPay/dt+dPby/dt)
                            
                            ampSocVect[2] = ampSoc * (i_aZ[-1] + i_bZ[-1]) * cosRand
                            # z-component  (dPaz/dt+dPbz/dt)
                            #ampRes = np.abs(ampSocVect[0])  # right part of M.Eq. = (dPax/dt+dPbx/dt)
                            ampRes = np.abs(ampSocVect[2]) # this was 0, now corrected to 2 !!!
                            socCurrentPowerList.append(ampRes)  # add socs for given j and t
                        #tIntern1 = np.arange(0, tFin, tStepODE)

                        # region modify IC for different j-socs  for next time in ODE
                        yInitArray[0, j] = P_aX[-1]  # = result_odeint[:,0][-1]
                        yInitArray[1, j] = i_aX[-1]  # = result_odeint[:,1][-1]
                        yInitArray[2, j] = P_aY[-1]  # = result_odeint[:,2][-1]
                        yInitArray[3, j] = i_aY[-1]  # = result_odeint[:,3][-1]
                        yInitArray[4, j] = P_aZ[-1]  # = result_odeint[:,4][-1]
                        yInitArray[5, j] = i_aZ[-1]  # = result_odeint[:,5][-1]
                        yInitArray[6, j] = P_bX[-1]  # = result_odeint[:,6][-1]
                        yInitArray[7, j] = i_bX[-1]  # = result_odeint[:,7][-1]
                        yInitArray[8, j] = P_bY[-1]  # = result_odeint[:,8][-1]
                        yInitArray[9, j] = i_bY[-1]  # = result_odeint[:,9][-1]
                        yInitArray[10, j] = P_bZ[-1]  # = result_odeint[:,10][-1]
                        yInitArray[11, j] = i_bZ[-1]  # = result_odeint[:,11][-1]
                        yInitArray[12, j] = N0[-1]  # modify init cond.
                        yInitArray[13, j] = N1[-1]
                        yInitArray[14, j] = N2[-1]
                        yInitArray[15, j] = N3[-1]
                    # endregion
                    # - - - - - - end loop for j all socs
                    
                    self.ModifyAmplOfSocs(gridLoc,periodSoc,socCurrentPowerList=socCurrentPowerList,freq=freqSoc0)
                    
                    tInit = t
            # - - - end loop for i,t
            self._t2 = np.arange(0, tFin, 1)            

            ColorPrintR(f"\n NSocsOutCyls{self._NSocsOutCyls}. Done FDTD simulations.")
            
            Ex = gridLoc.E[:, :, :, 0]
            Ey = gridLoc.E[:, :, :, 1]
            Ez = gridLoc.E[:, :, :, 2]
            self._ex, self._ez = Ex, Ez
            self._gridEnerTotal = bd.sum(gridLoc.E**2 + gridLoc.H**2, -1)  # density of grid.grid_energy   for time = t
# - - - - - - - - - - - - - - - - - - -

        #region emitters correlations
            #isShowCorrel = True
            isShowCorrel = False
            #isShowCorrel = self.whatCalc == "Corr vs Wp"            
            isShowCorrel = "Corr vs Wp" in self.whatCalc  
            isShowCorrelPlot = "Corr vs Wp plot" in self.whatCalc         
            
            if isShowCorrel == True:
                    tIntern1 = np.arange(0, tFin, tStepODE)
                    tIntern1a, allPhCurr, i_abs = CalcPhotCurrForAllSocsSimple2(NSocsOutCyls, i_aXSum_list, i_aYSum_list, i_aZSum_list, tAll, tIntern1)
                    
                    shp = np.shape(allPhCurr)
                    print(f"{shp=}")
                    i_Ph_x1 = allPhCurr[0][:]                
                    shp1 = np.shape(i_Ph_x1)
                    print(f"{shp1=}")
                    
                    ColorPrintR(f"{len(tIntern1a)=},{len(i_Ph_x1)=}") #, {1+lines*line=}")

                    i_Ph_x = np.zeros((4,shp1[0]))
                    i_Ph_y = np.zeros((4,shp1[0]))
                    i_Ph_z = np.zeros((4,shp1[0]))
                    i_abs0 = np.zeros((4,shp1[0]))


                    # 0+0-x, 1+0-y, 2+0-z 0-st emitter x,y,z components
                    i_Ph_x[0,:] = allPhCurr[0+0][:] #z -component
                    i_Ph_x[1,:] = allPhCurr[0+3][:] 
                    i_Ph_x[2,:] = allPhCurr[0+6][:] 
                    i_Ph_x[3,:] = allPhCurr[0+9][:] 

                    i_Ph_y[0,:] = allPhCurr[1+0][:] #z -component
                    i_Ph_y[1,:] = allPhCurr[1+3][:] 
                    i_Ph_y[2,:] = allPhCurr[1+6][:] 
                    i_Ph_y[3,:] = allPhCurr[1+9][:] 

                    i_Ph_z[0,:] = allPhCurr[2+0][:] #z -component
                    i_Ph_z[1,:] = allPhCurr[2+3][:] 
                    i_Ph_z[2,:] = allPhCurr[2+6][:] 
                    i_Ph_z[3,:] = allPhCurr[2+9][:] 

                    for i in range(4):
                        i_abs0[i,:] = np.sqrt(i_Ph_x[0+i*1][:]**2+i_Ph_y[0+i*1][:]**2+i_Ph_z[0+i*1][:]**2)

                                                       
                    corrXY = np.zeros((4,4,2*len(tIntern1a)-1))
                    #isShowCorrelPlot = self.isShowCorrelPlot

                    #fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6+4,4+2))
                    if isShowCorrelPlot == True:
                        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6+4,4+2))
                        fontSz=11
                        
                        thisTitle = \
                        f"Case {self._dim}D,Soc={self._NSoc}_{self._NSocsOutCyls},Nz={self._Nz},geom={self.GeomSocs[:4]},hCyl={self._hCyl},pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]"
                        
                        fig.suptitle(thisTitle +r", $i_{ph}(t)$ and emitter correlations:", fontsize=fontSz)
                        
                        ax1.plot(tIntern1a, i_Ph_z[0,:],'-', label="i_Ph_z0") # 0-emitter, y)   
                        ax1.plot(tIntern1a, i_Ph_z[1,:],'-', label="i_Ph_z1")
                        ax1.plot(tIntern1a, i_Ph_z[2,:],'-', label="i_Ph_z2")
                        ax1.plot(tIntern1a, i_Ph_z[3,:],'-', label="i_Ph_z3") # 3-emitter 
                        #ax1.title(f"{omegaP=:.2e}")
                        ax1.legend()
                        ax1.set_xlabel("t"); ax1.set_ylabel("i_Ph_z 0..3"); ax1.grid(True)
                        ax1.set_title(f"(a) $\omega_p$={omegaP:.2e}", fontsize=fontSz)
                    # - - - end if isShowCorrelPlot == True: - - - - -        
                    corrXY = np.zeros((4,4,2*len(tIntern1a)-1)) 
                    listCorrIJ_loc = []                   
                    for i in range(0,4):
                            for j in range(i+1,4):
                                # calc correl:
                                if 0: # calc correl of i_absAverT of emitters   
                                    sigY = i_abs0[j,:] #debug
                                    sigX = i_abs0[i,:] #debug
                                    self.infoCorr = "_2d |i|"
                                    # sigY = i_Ph_y[j,:] #debug
                                    # sigX = i_Ph_y[i,:] #debug
                                else:  #OK                              
                                    sigY = i_Ph_z[j,:]
                                    sigX = i_Ph_z[i,:] 
                                    self.infoCorr = "_2d i_z"

                                if 0: # old calc                                                                       
                                    #sigX = sigX/np.max(sigX); sigY = sigY/np.max(sigY);     
                                    sigX -= np.mean(sigX); sigY -= np.mean(sigY)   

                                    #corrXY0 = signal.correlate(sigY, sigX, mode='full')
                                    corrXY[i,j,:] = signal.correlate(sigY, sigX, mode='full')[:]                                    
                                else: # new from SEM_EDOF
                                    corrXY[i,j,:] = CalcCcorSEM_EDOF(sigX,sigY)[:]
                                
                                lags = signal.correlation_lags(len(sigX), len(sigY))
                                #isNormalCorr = True #normalize
                                isNormalCorr = False #normalize
                                if isNormalCorr == True:
                                    corrXY[i,j] = np.array(corrXY[i,j])
                                    corrXY[i,j] /= np.max(corrXY[i,j])
                                                    # corrXX /= np.max(corrXX)
                                                    # corrYY /= np.max(corrYY)
                        # plot corrXY for 0 and 1 emitters - - - - - - - - - -
                            
                                if isShowCorrelPlot == True:
                                    ax2.set_xlabel("lags"); ax2.set_ylabel(f"$corr(i_p$_{i},{j})"+f'{self.infoCorr}'); ax2.grid(True)
                                    ax2.set_title(f"(b) socsOut={NSocsOutCyls}, {len(sigX)=})", fontsize=fontSz)
                                    ax2.plot(lags+100*i*0, corrXY[i,j],label=f"{i},{j}")
                                    ax2.legend()                                    
                                    plt.tight_layout()
                                listCorrIJ_loc.append(corrXY[i,j]) # append all ij correlators   
                    #end for i,j
                    
                    listCorrAllwpIJ.append(listCorrIJ_loc) # append lists of all ij correlators for all wP

                    if isShowCorrelPlot == True:
                        plt.show()
                    
                    absDiffXY1 = Compare2(iPh_corrList1=corrXY[0,1], iPh_corrList2=corrXY[0,2])
                    absDiffXY2 = Compare2(iPh_corrList1=corrXY[0,1], iPh_corrList2=corrXY[0,3])
                    absDiffXY3 = Compare2(iPh_corrList1=corrXY[1,2], iPh_corrList2=corrXY[2,3])
                    absDiffXY4 = Compare2(iPh_corrList1=corrXY[0,1], iPh_corrList2=corrXY[1,2])
                    absDiffXY5 = Compare2(iPh_corrList1=corrXY[0,1], iPh_corrList2=corrXY[2,3])
                    absDiffXY6 = Compare2(iPh_corrList1=corrXY[0,2], iPh_corrList2=corrXY[1,2])
                    absDiffXY7 = Compare2(iPh_corrList1=corrXY[0,2], iPh_corrList2=corrXY[2,3])
                        
                    diffsAllWpCorrs2.append([
                            omegaP, absDiffXY1, absDiffXY2, absDiffXY3, absDiffXY4, absDiffXY5, absDiffXY6, absDiffXY7
                            ])
            # - - - end if isShowCorrel == True: - - - - -        
            #endregion emitters correlations 
                
# - - - - - - - - - - - - - - - - - - -
            [JqpTotal, JqpTotalAver] = Calc_JqpTotalAverH_vs_Time_Advan(
                gridLoc, JqpTotal_List, JqpTotalAver_List, t)  # modify JqpTotal_List, JqpTotalAver_List
            
            ColorPrintY(f"\n {JqpTotal=:.3}, {JqpTotalAver=:.3}, {omegaP=:.3}, NSoc={NSoc}[{self._NSocsOutCyls}]\n")            

            listJQP.append(JqpTotal)
            listJQP_aver.append(JqpTotalAver)
            
            ColorPrintM("Delete gridLoc, equation4lvl:")
            #if self.isGcCollect == True:
            if self.isUseFuturePool == False:
            
                del gridLoc
                del equation4lvl

                import gc

                # Returns the number of objects it has collected and deallocated
                collected = gc.collect()
                # Prints Garbage collector as 0 object
                print("Garbage collector: collected", "%d objects." % collected)
                ColorPrintM("Deleted.")
        # - - - -  end if omegaP
        
        return JqpTotal, JqpTotalAver, diffsAllWpCorrs2, listCorrAllwpIJ        
    # - -end SimpleCalcJqp- - - -    
    # - - - - - - - CreateStructAndSocsSimple - - - - - - - - - -
    def CreateStructAndSocsSimpleOld(
        self, gridLoc, NSoc, indRefr, periodSoc, nSunSocs=0, info="info"
    ):  # return [gridLoc, NSoc]
        isDebug = self._isDebug
        seed0 = int(self._seed * 1)
        lenObj = self._diamExt  # 10 + 5 #!!debug

        [gridLoc, infoGeneral2D] = self.CreateWalledCylinders(
            gridLoc, lenObj, indRefr, info, isDrude=True
        )

        if NSoc == 2:
            (gridLoc, NSoc, NSocsOutCyls) = GenerateTwoQD(
                NSouce=NSoc,
                grid=gridLoc,
                periodSoc=periodSoc,
                seed=seed0,
                ampls=[self._ampl1, self._ampl2],
            )
        else: #NSoc != 2
            # (gridLoc, NSoc, NSocsOutCyls) = GenerateRandomSocs2D(
            #     NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
            # )
            if self._useSocsInCyls == False:
                    ColorPrintC("Use GenerateCicleSocs2D = False")
                    (grid, NSoc, NSocsOutCyls) = GenerateRandomSocs2D( #rand
                        NSouce=NSoc, grid=grid, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                )
            else: #self._useSocsInCyls == True
                   ColorPrintM("Use GenerateCicleSocs2D = True")
                   [grid, NSoc, NSocsOutCyls] = GenerateCicleSocs2D( #circ socs$
                        NSouce=NSoc, grid=grid, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT, disp=50, rXY=25
                    )     

        ic(NSoc)
        ic(NSocsOutCyls)
        # print(f'At t=0 the number of random sources + central source = {len(grid.sources)}.')
        print(
            f"Init random sources = {NSoc},  number of random sources out of cyls = {NSocsOutCyls}."
        )
        print(f"{NSocsOutCyls=}\n")
        self._NSocsOutCyls = NSocsOutCyls
        NSoc = len(gridLoc.sources)
        ic(NSoc)
        return [gridLoc, NSoc]  # CreateStructAndSocsSimple
    # - - - - - - - CalcFieldInSocPos - - - - - - - - - -
    def CalcFieldInSocPos(
        self,
        grid,
        nSocs,
        yInitArray,
        t,
        equation4lvl,
        tStepODE,
        N0Sum_list,
        N1Sum_list,
        N2Sum_list,
        N3Sum_list,
        P_aXSum_list,
        P_aYSum_list,
        P_aZSum_list,
        photoCurr_aXSum_list,
        photoCurr_aYSum_list,
        photoCurr_aZSum_list,
        socCurrentPowerList,
        tOff,
        t0,
        tFin,
    ):
        yInit = []
        # print ('\n-----------------------------------------------------------\n')
        j = 0
        ic(nSocs)
        for j1 in range(0, nSocs):  # for all the sources  , OKO
            ic(j1)
            # for j1 in range(0, nSocs-1): # debug,for all the sources
            # print(f'{j1=}, {j=}') #, end='\r')
            xx, yy, zz = (
                grid.sources[j1].x,
                grid.sources[j1].y,
                grid.sources[j1].z,
            )  # get j-source [there are exactly nSocs sources!]           

            if j >= self._NSocsOutCyls:
                break
            if self._numSunSocs > 0:
                j = j + 1
            else:
                j = j1
            # if (self._numSunSocs == 0 and  j >= self._NSocsOutCyls):
            #     break
            vectFieldInPosSoc = grid.E[xx, yy, zz]  # get field value in the position of j-source position
            if t > tOff:  # take off sources
                #!!vectFieldInPosSoc = np.zeros_like(vectFieldInPosSoc)
                ColorPrintM(f"\r{t=}>{tOff}, so in points of socs: vectFieldInPosSoc = 0, laserFact={self._ampLaserSoc}!",sEnd="\r")
                self._ampLaserSoc = 0.0 # amps socs = 0!! deb!
                #that is amplitude ampTmp = self._ampLaserSoc for field in laser nanoemitters!
                # in self.ModifyAmplOfSocs
            if (
                np.isnan(vectFieldInPosSoc[0]) == True
                or np.isnan(vectFieldInPosSoc[0]) == True
                or np.isnan(vectFieldInPosSoc[0]) == True
            ):
                ColorPrintR(f"t={t}, vectFieldInPosSoc[0]={vectFieldInPosSoc[0]}")
                vectFieldInPosSoc = [0.0, 0.0, 0.0]
                ColorPrintY(str(vectFieldInPosSoc[0]))
            # solution eq. for P,i,N vs tIntern at fixed E:
            # print(f'Init ODE: t0={t0},tFin={tFin},yInit[14]={yInit[14]:.4},yInit[15]={yInit[15]:.4}')
            # - ODE --->>
            yInit[:] = yInitArray[:, j]
            tol = 1e-10
            result_odeint = equation4lvl.MainEquation4lvl(
                vectorE=vectFieldInPosSoc,
                t0=t0,
                tFin=tFin,
                tStepODE=tStepODE,
                yInit=yInit,
                tol=tol,
            )  # use in ODE
            # <<---ODE-

            # used for all sources!
            # get result ODE for current tFin:
            N0, N1 = (
                result_odeint[:, 12],
                result_odeint[:, 13],
            )  # get populations from ODE
            N2, N3 = result_odeint[:, 14], result_odeint[:, 15]

            P_aX = result_odeint[:, 0]
            i_aX = result_odeint[:, 1]
            P_aY = result_odeint[:, 2]
            i_aY = result_odeint[:, 3]
            P_aZ = result_odeint[:, 4]
            i_aZ = result_odeint[:, 5]
            P_bX = result_odeint[:, 6]
            i_bX = result_odeint[:, 7]
            P_bY = result_odeint[:, 8]
            i_bY = result_odeint[:, 9]
            P_bZ = result_odeint[:, 10]
            i_bZ = result_odeint[:, 11]
            # - - - accomulate current values to lists
            N0Curr_list = N0.tolist()
            N1Curr_list = N1.tolist()
            N2Curr_list = N2.tolist()
            N3Curr_list = N3.tolist()
            P_aXCurr_list = P_aX.tolist()
            P_aYCurr_list = P_aY.tolist()
            P_aZCurr_list = P_aZ.tolist()
            i_aXCurr_list = i_aX.tolist()
            i_aYCurr_list = i_aY.tolist()
            i_aZCurr_list = i_aZ.tolist()

            N0Sum_list.append(N0Curr_list)
            N1Sum_list.append(N1Curr_list)
            N2Sum_list.append(N2Curr_list)
            N3Sum_list.append(N3Curr_list)

            P_aXSum_list.append(P_aXCurr_list)
            P_aYSum_list.append(P_aYCurr_list)
            P_aZSum_list.append(P_aZCurr_list)
            photoCurr_aXSum_list.append(i_aXCurr_list)
            photoCurr_aYSum_list.append(i_aYCurr_list)
            photoCurr_aZSum_list.append(i_aZCurr_list)

            ampSocVect = np.zeros((3))
            cosRand = 1
            if 1:
                ampTmp = self._ampLaserSoc
                ampSocVect[0] = ampTmp * (i_aX[-1] + i_bX[-1]) * cosRand
                # x-component  (dPax/dt+dPbx/dt)
                ampSocVect[1] = ampTmp * (i_aY[-1] + i_bY[-1]) * cosRand
                # y-component  (dPay/dt+dPby/dt)
                ampSocVect[2] = ampTmp * (i_aZ[-1] + i_bZ[-1]) * cosRand
                # z-component  (dPaz/dt+dPbz/dt)
                # ampRes = np.abs(ampSocVect[0]) # right part of M.Eq. = (dPax/dt+dPbx/dt)
                # ampRes = np.sqrt(ampSocVect[0]**2 +ampSocVect[1]**2 + ampSocVect[2]**2) # right part of M.Eq. = |dPa/dt+dPx/dt|
                ampRes = np.linalg.norm(ampSocVect)
                socCurrentPowerList.append(ampRes)  # add socs for given j and t
                print(f"\t\t\t\t\t\tampSocVect={ampSocVect}") #!!

            tIntern1 = np.arange(0, tFin, tStepODE)

            # region modify IC for different j-socs
            yInitArray[0, j] = P_aX[-1]  # = result_odeint[:,0][-1]
            yInitArray[1, j] = i_aX[-1]  # = result_odeint[:,1][-1]
            yInitArray[2, j] = P_aY[-1]  # = result_odeint[:,2][-1]
            yInitArray[3, j] = i_aY[-1]  # = result_odeint[:,3][-1]
            yInitArray[4, j] = P_aZ[-1]  # = result_odeint[:,4][-1]
            yInitArray[5, j] = i_aZ[-1]  # = result_odeint[:,5][-1]
            yInitArray[6, j] = P_bX[-1]  # = result_odeint[:,6][-1]
            yInitArray[7, j] = i_bX[-1]  # = result_odeint[:,7][-1]
            yInitArray[8, j] = P_bY[-1]  # = result_odeint[:,8][-1]
            yInitArray[9, j] = i_bY[-1]  # = result_odeint[:,9][-1]
            yInitArray[10, j] = P_bZ[-1]  # = result_odeint[:,10][-1]
            yInitArray[11, j] = i_bZ[-1]  # = result_odeint[:,11][-1]
            yInitArray[12, j] = N0[-1]  # modify init cond.
            yInitArray[13, j] = N1[-1]
            yInitArray[14, j] = N2[-1]
            yInitArray[15, j] = N3[-1]
            # endregion
            
        # - - - - - - end loop for j all socs
        return tIntern1  # CalcFieldInSocPos

     # - - - - - - - FinalSaveFiles - - - - - - - - - -
    # - - - - - - - FinalSaveFiles - - - - - - - - - -
    def FinalSaveFiles(self, hasSaveCSV, hasCalcIPR, hasCalcElCurrentCNT, EnerTotal3D):
        print("\nEntering FinalSaveFiles:\n")
        nReduceSize = 2
        dataForML = []
        t0a = time.time()
        listIPR = self._listIPR
        listLocalis = self._listLocalis
        listOmegaP = self._omegas
        list_JqpTotal = self._list_JqpTotal
        list_JqpTotalAver = self._list_JqpTotalAver
        pSymb = ""

        seed = self._seed
        if hasSaveCSV == True:
            # - - - - - - - - - Save file csv 2D for ML
            if hasCalcIPR == True:
                fNameSaveCntIpr11 = f"IPR_WpSd{int(seed)}NSoc{self._NSoc}_{self._NSocsOutCyls}_tFin{self._tFin}_2D_"
            if hasCalcElCurrentCNT == True:
                fNameSaveCntIpr11 = f"JQP_WpSd{int(seed)}NSoc{self._NSoc}_{self._NSocsOutCyls}_tFin{self._tFin}_2D_"
            shp2 = np.shape(EnerTotal3D)

            fNameSaveCntIpr11 += (str(shp2[0]) + "x" + str(shp2[1])) + pSymb
            fNameSaveCntIpr11 = ChangeFileName(fNameSaveCntIpr11, exten=".csv")

            np.savetxt(
                fNameSaveCntIpr11, dataForML, delimiter=", ", fmt="% s"
            )  # Save file csv energy(features) with IPL (class) for ML
            ColorPrintG("\tData are saved to file: " + fNameSaveCntIpr11)
        else:
            ColorPrintR("\tData NOT saved to CSV file!")
        if hasCalcIPR == True:
            self._listIPR = listIPR
            self._listLocalis = listLocalis
        if hasCalcElCurrentCNT == True:
            self._list_JqpTotal = list_JqpTotal
            self._list_JqpTotalAver = list_JqpTotalAver

        # flExten = f'_{self._sizeBgn}_{self._iStepC}_{self._iShiftCNT}_'
        flExten = f'_{self._sizeBgn}_{self._numCylsInX}_{self._iStepC}_{self._iShiftCNT}_'
        self._listOmegaP = listOmegaP
        # self._listIPR = listIPR
        # self._listLocalis = listLocalis
#         if 0: #debug parall
#             self._filtered_arrList = filtered_arrList

#         # self._list_JqpTotal = list_JqpTotal

#             self._t2ListList = t2ListList
#             self._IntensTotListList = IntensTotListList

        if self._isSaveMLab == True:  # save to MLab mat
            self.SaveToMLab(infoFName=self._fNameClass + "FromFinal2D")
        t1 = time.time()
#         print(f"Sequencial: Execution time {t1 - t0:.2} s")
#         print(f"\t-- Time of calculations: {time.time() - start_time:.2} seconds ---")

#         print(f"Total time: {timerBgn(t0, t1)}")

        x0Omega = listOmegaP
        x0Omega = np.array(x0Omega)
        # y0Omega = listIPR if hasCalcIPR == True else list_JqpTotal # use not average
        y0Omega = listIPR if hasCalcIPR == True else list_JqpTotalAver  # use average
        #z0 = listLocalis
        # end if no parall calc

        xLog = np.log(x0Omega)  # log(omega)
        y = y0Omega  # IPR or JqpTotal or JqpTotalAver
        hCyl = self._hCyl
        Nz = self._Nz

        if 1:  # Fitting of current
            #yy = y / y[-1]  # normalize to last element
            mx0 = np.max(y)
            if mx0 != 0:
                yy = y / mx0
            else:
                print(f"Error? {mx0=}")   
                yy = y

            a1, b1 = 0.1*5, 20+2
            print(f"Init guess: {a1=:.3g}, {b1=:.3g}")
            guess = [a1, b1]
            [aApr, bApr, perr] = self.FoundFitt = CalcFitting(xLog, yy, "******", guess)
            # [a1, b1] = aApr, bApr
            sInfo = f"After CalcFitting finally: {aApr=:.3g}, {bApr=:.3g}, omega_c=exp(b1)={np.exp(bApr):.3g}, {perr=}"
            print(sInfo)
            
        if 1:  # save files omegas, IPR/JQP
            tl0 = f"{seed=}_NSoc={self._NSoc}_{self._NSocsOutCyls}_{nReduceSize=}_tFin{self._tFin}_wlng={self._wlengthSoc},{hCyl=}_"
            tl1 = "omegas_" + tl0

            fn = tl1 + flExten # + "3D.dat"
            fn = ChangeFileName(fn, exten = "2D.dat")
            np.savetxt(fn, self._omegas)
            print("\tSaved: " + fn)
            if hasCalcIPR == True:
                tl2 = "IPR_" + tl0
            if hasCalcElCurrentCNT == True:
                tl2 = "JQP_av" + tl0
            fn = tl2 + flExten # + "3D.dat"
            fn = ChangeFileName(fn, exten = "2D.dat")
            np.savetxt(fn, y0Omega)
            print("\tSaved: " + fn)
        # region plots IPR/JQP vs omega
        import matplotlib.pyplot as plt

        plt.plot(xLog, y, "--o")
        plt.xlabel(r"$\omega_p$")
        # plt.ylabel('y')

        if hasCalcIPR == True:
            plt.ylabel("IPR")
            thisTitle = f"IPR vs w_p"
        else:
            plt.ylabel("Jqp_av")
            thisTitle = f"Jqp_av vs w_p"
        thisTitle = (
            thisTitle
            #+ f"sd=,{seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin},$\lambda$={self._wlengthSoc},{hCyl=},{self._polarField},{self._orient}"
            + f",sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin}"
            + f",lmb={self._wlengthSoc},{hCyl=},{self._polarField},{self._orient}"
            + f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}],[{self._numCylsInX},{self._numCylsInY}]"
        )
        plt.title(thisTitle, fontsize = 10)

        plt.grid(True)

        if 1:
            if hasCalcIPR == True:
                fn = f"IPR vs Wp {seed=},NSoc={self._NSoc}[{self._NSocsOutCyls}],wlng={self._wlengthSoc}"
            if hasCalcElCurrentCNT == True:
                fn = f"J_av_vsWp,sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},wlng={self._wlengthSoc}"
            fn = fn + f"_{hCyl=}_2D_"
            filePath = ChangeFileName(fn)
            plt.savefig(filePath)
            print(f"\tSaved: {filePath}")
        plt.show()
        # endregion

        print("\nLeaving FinalSaveFiles.\n")
        return [x0Omega, y, sInfo]

    # - - - - - - - ShowNearFar - - - - - - - - - -
    def ShowNearFar(self):
        isCalcNearFar = self.isCalcNearFar
        if isCalcNearFar == True:
            saveMLab = self._isSaveMLab
            cl_NearFar = Cl_NearFar()  
            #fld2D_1 =  self._hx[:,:] #OK
            fld2D_1 =  self._ez[:,:] #OK-2
            sizeBgn = int(self._sizeBgn)
            fld2D_1 = fld2D_1.reshape(sizeBgn,sizeBgn) 

            fld2D_2 =  self._hy[:,:] 
            fld2D_2 = fld2D_2.reshape(sizeBgn,sizeBgn)  

            paramField = [fld2D_1, fld2D_2] #self._ex #[arrPlot[:,:,T]]            
            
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
                isShowFig3 = True
                # isShowFig4 = True
                # isShowFig5 = True
                # isShowFig6 = True
                isShowFig7 = True
                isShowFig8 = True
                #isShowFig9 = True

            paramsFigsShow = [isShowFig1,isShowFig2,isShowFig3,isShowFig4,isShowFig5 \
                            , isShowFig6,isShowFig7,isShowFig8,isShowFig9]
            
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
                isSaveFig3 = True
                # isSaveFig4 = True
                # isSaveFig5 = True
                # isSaveFig6 = True
                isSaveFig7 = True
                isSaveFig8 = True
                #isSaveFig9 = True

            paramsFigsSave = [isSaveFig1,isSaveFig2,isSaveFig3,isSaveFig4,isSaveFig5 \
                            , isSaveFig6,isSaveFig7,isSaveFig8,isSaveFig9]
            
            infoFromFDTD2NearFar = f"Wp={self._drudeOmegaP:.1e},tF={self._tFin},Soc={self._NSoc}."
            cl_NearFar.InitParams(paramField = paramField, paramsFigsShow = paramsFigsShow, paramsFigsSave=paramsFigsSave, infoNF = infoFromFDTD2NearFar)            

            cl_NearFar.MainCalc(info01 = infoFromFDTD2NearFar,  saveMLab=saveMLab) 

    #- - - - - - - - - - -
        ColorPrintR("\nDone Calculate.")    

# ***************************************************

# - - - - - - - - - - -  - - - - - - - - - - - - - - - - - - - - - - - -
    def MainWpCalc_2D(self, whatCalc):                     
            #from tkinter import messagebox
            # pSymb="p"
            #pSymb = ""
            self.whatCalc = whatCalc
            SPEED_LIGHT = c #: float = 299_792_458.0  # [m/s] speed of light
            start_time = time.time()
            t0 = time.time()
            t0a = time.time()
            listIPR = []
            listLocalis = []
            listOmegaP = []
            list_JqpTotal = []
            list_JqpTotalAver = []
            self.PlotPermittivityInPlane()

            # periodTime =self._LengthScale / SPEED_LIGHT
            # indRefr = self._indRefr
            # lenObj = self._diamExt
            # t2ListList = []
            # IntensTotListList = []
            # dataForML = []
            # filtered_arrList = []

            isParallel = True
            nThreads = 5
            hasCalcIPR = self._hasCalcIPR
            hasCalcElCurrentCNT = self._hasCalcElCurrentCNT
            nReduceSize = 2
            #randRegime = 1
    
            # start_time = time.time()
            
            # textToShow = f"Use tFin={self._tFin}, saveMLab={self._isSaveMLab}, spaceShiftCNT={self._spaceShift}, NSoc={self._NSoc}, choiseOfRegime0={self._choiseOfRegime}" \
            # + f"\n{self.strGeomSocInfoArr=}, {self._diamExt=}, {self._width=}" \
            # + f"\n{self._seed=}, {self._sizeBgn=}, {self._hCyl=} whatCalc={self.whatCalc}" \
            # + f"\n\n{self._choiseOfRegime=}, {self._numCylsInX=}, {self._numCylsInY=}" \
            # + f"\n{self._iStepC=}, {self._jStepC=}, {self._jShiftCNT=}" \
            # + f"\n{nReduceSize=}, {isParallel=}, {nThreads=}"\
            # + f"\n{self._drudeOmegaP=:.2e}, {self._wlengthSoc=},{self._omegaA=}" \
            # + f"\n{self._dim=}, {self._regPlaneSoc=}, ampPlSocs={self._ampPlaneSoc:.2e}"

            textToShow = f"tFin={self._tFin}, saveMLab={self._isSaveMLab}, NSoc={self._NSoc}, choiseOfRegime={self._choiseOfRegime}" \
            + f"\nstrGeomSocInfoArr={self.strGeomSocInfoArr}, diamExt={self._diamExt}, width={self._width}" \
            + f"\nseed={self._seed}, sizeBgn={self._sizeBgn}, hCyl={self._hCyl}, whatCalc={self.whatCalc}" \
            + f"\n\nchoiseOfRegime={self._choiseOfRegime}, numCylsInX={self._numCylsInX}, numCylsInY={self._numCylsInY}" \
            + f"\niStepC={self._iStepC}, jStepC={self._jStepC}, jShiftCNT={self._jShiftCNT}" \
            + f"\n{isParallel=}, {nThreads=}"\
            + f"\ndrudeOmegaP={self._drudeOmegaP:.2e}, wlengthSoc={self._wlengthSoc},omegaA={self._omegaA}" \
            + f"\ndim={self._dim}, regPlaneSoc={self._regPlaneSoc}, ampPlSocs={self._ampPlaneSoc:.2e}"


            print("textToShow=\n"+textToShow)
            if self.isUseFuturePool == False:
                sg.popup_no_buttons("Information.", textToShow, keep_on_top=True, non_blocking=True,relative_location = (650,270))  #OK          
                        
                answer = sg.popup_yes_no("Question", "Do you want to execute Main-2D?",relative_location = (250,270))
                #answer = sg.popup_yes_no("Question", "Do you want to execute Main-2D?")
                if answer == "No":
                            sys.exit("\nExit Main.\n")
                
                sg.theme("Dark Blue 8")
            
            t0a = time.time()
            diffsAllWpCorrs = []
            if isParallel == True:
                        # - - - - - - - - - - - - - - - -
                        def f1Pool(x,par):
                                    results = [pool.map(self.SimpleCalcJqp, x)]
                                    return results[0]    
                        
                        import multiprocessing as mp
                        n_cpu = mp.cpu_count()
                        # n_cpu = 2
                        # nThreads = n_cpu
                        # nThreads = 2+3
                        #isCalcDetail = True #OK
                        isCalcDetail = False #also OK
                        n100 = 10-0
                        n100 = 20
                        #n100 = 30-0
                        print(f"{isCalcDetail=}, {n100=}")
                        print(f"Number of cpu: {mp.cpu_count()}, {nThreads=}")
                        pool = mp.Pool(processes=nThreads + 1)
                        self._showProgress = False
                        if 1:
                                ln10 = np.log(10) 
                                # x1,x2,x3,x4 = 9,11.5,13,15
                                # n1,n2,n3 = 5, 7*2, 5    
                                #x1,x2,x3,x4 = 9,11-0.5,13+0.5,15
                                ##x1,x2,x3,x4 = 9,11-0.5*0,13+0.5*0,15
                                x1,x2,x3,x4 = 9,11,13,15

                                n1,n2,n3 = 5+1+0, 16, 5    
                                omegas = MakeLinSpaceAll (x1, x2, x3, x4, n1, n2, n3)

                        omegas = np.exp(omegas*ln10)
                        omegas = omegas.flatten()                    
                        print(f"{omegas=}, {len(omegas)}")            

                        if hasCalcElCurrentCNT == True:
                                    if self.isUseFuturePool == False:
                                        results = [pool.map(self.SimpleCalcJqp, omegas)] # OK  
                                   # results = [pool.map(self.long_worker2D, omegas)] #!! bad
                                    else: # use when progrbars
                                        with concurrent.futures.ThreadPoolExecutor(max_workers=5) as executor:                        
                                            res =  executor.submit(self.long_worker2D, omegas)        
                                            return_value = res.result()  
                                            return_value = np.array(return_value)  
                                            return_value = return_value.transpose()
                                            results = return_value
                        
                        if isCalcDetail == True: # 2-- detailed
                                    nDetail = 16
                                    regPlaneSoc = self._regPlaneSoc
                                    y77 = (results[0])
                                    xAll,yAll = CalcArrWithDetails(omegas,y77,f1Pool,nDetail=nDetail, regPlaneSoc=regPlaneSoc)
                                    omegas = xAll
                                    results = np.zeros((1,len(yAll),2))
                                    results[0,:,1] = yAll[:]

                        self._omegas = omegas
                        t1 = time.time()
                        print(f"Parallel: Execution time {t1 - t0:.2} s")
                        print(f"\t-- Time of calculations: {time.time() - start_time:.2} seconds ---")
                        print(f"Total time: {timerBgn(t0, t1)}")

                        print(" Plotting...")
                        points = len(results[0])
                        print(f"{points=}")  # , h = {h:.2}')
                        listIpr = []
                        listL_locs = []

                        list_JqpTotal = []
                        list_JqpTotalAver = []
                        list_diffWpCorr=[]
                        list_CorrAllwpIJ=[]

                        for i in range(points):
                            if hasCalcIPR == True:
                                    ipr = results[0][i][0]
                                    listIpr.append(ipr)
                                    l_loc = results[0][i][1]
                                    listL_locs.append(l_loc)

                            if hasCalcElCurrentCNT == True:
                                    if self.isUseFuturePool == False:
                                        JqpTotal = results[0][i][0]
                                        JqpTotalAver = results[0][i][1]
                                        diffWpCorr3 = results[0][i][2]
                                        CorrAllwpIJ = results[0][i][3]
                                    else:  #with progrbars  
                                        JqpTotal = results[0][i]
                                        JqpTotalAver = results[0][i]#[1]
                                        diffWpCorr3 = results[0][i]#[2]

                                    list_JqpTotal.append(JqpTotal)                                    
                                    list_JqpTotalAver.append(JqpTotalAver)                                    
                                    list_diffWpCorr.append(diffWpCorr3)
                                    list_CorrAllwpIJ.append(CorrAllwpIJ)

                        if 1:
                            #print(results)

                            if hasCalcIPR == True:
                                    print(listIpr)
                                    print(listL_locs)

                            if hasCalcElCurrentCNT == True:
                                    # print(list_JqpTotal)
                                    # print(list_JqpTotalAver)
                                    self._list_JqpTotal = list_JqpTotal
                                    self._list_JqpTotalAver = list_JqpTotalAver
                                    self.diffsAllWpCorrs = list_diffWpCorr
                                    self.listCorrAllwpIJ = list_CorrAllwpIJ

                        EnerTotal3D = np.zeros((10,10,10)) #debug
                        
                        #isShowCorrel = self.whatCalc == "Corr vs Wp"
                        isShowCorrel2 = "Corr vs Wp" in self.whatCalc
                        if isShowCorrel2 == True:
                            #print(f"\n{list_diffWpCorr=}\n")  

                            xx, yy1,yy2,yy3,yy4,yy5,yy6,yy7 = [],[],[],[],[],[],[],[]
                            for i in range(len(list_diffWpCorr)):
                                xx.append(list_diffWpCorr[i][0][0])
                                yy1.append(list_diffWpCorr[i][0][1])
                                yy2.append(list_diffWpCorr[i][0][2])
                                yy3.append(list_diffWpCorr[i][0][3])
                                yy4.append(list_diffWpCorr[i][0][4])
                                yy5.append(list_diffWpCorr[i][0][5])
                                yy6.append(list_diffWpCorr[i][0][6])
                                yy7.append(list_diffWpCorr[i][0][7])

                            if 1: # plot points in the crit.zone
                                # def ColorLines(xx,yy1,x0,x1,m, info):
                                #     clr = list(mcolors.TABLEAU_COLORS)
                                #     yU, yL, yM = SplitPlotX3(xx,yy1, x0, x1)
                                #     plt.plot(xx, yL, '-o', color=clr[m], label=info)
                                #     plt.plot(xx, yM, 'ok', color=clr[m])
                                #     plt.plot(xx, yU, '-o', color=clr[m])                                     

                                xx = np.array(xx); x0,x1 = 1.3e11, 2.0e12

                                ColorLines(xx,yy1,x0,x1,1,'01-02')
                                ColorLines(xx,yy2,x0,x1,2,'01-03')
                                ColorLines(xx,yy3,x0,x1,3,'12-23')
                                ColorLines(xx,yy4,x0,x1,4,'01-12')
                                ColorLines(xx,yy5,x0,x1,5,'01-23')
                                ColorLines(xx,yy6,x0,x1,6,'02-12')
                                ColorLines(xx,yy7,x0,x1,7,'02-23')
                                '''
                                clr = list(mcolors.TABLEAU_COLORS)[0]
                                yU, yL, yM = SplitPlotX3(xx,yy1, x0, x1)
                                plt.plot(xx, yL, '-ok', xx, yM, 'ok',  xx, yU, '-ok')
                                
                                yU, yL, yM = SplitPlotX3(xx,yy2, x0, x1)
                                plt.plot(xx, yL, '-ob', xx, yM, 'ob',  xx, yU, '-ob')
                                
                                yU, yL, yM = SplitPlotX3(xx,yy3, x0, x1)
                                plt.plot(xx, yL, '-og', xx, yM, 'og',  xx, yU, '-og')

                                yU, yL, yM = SplitPlotX3(xx,yy4, x0, x1)
                                plt.plot(xx, yL, '-oc', xx, yM, 'oc',  xx, yU, '-oc')
                                
                                yU, yL, yM = SplitPlotX3(xx,yy5, x0, x1)
                                plt.plot(xx, yL, '-oy', xx, yM, 'oy',  xx, yU, '-oy')
                                
                                yU, yL, yM = SplitPlotX3(xx,yy6, x0, x1)
                                plt.plot(xx, yL, '-ow', xx, yM, 'ow',  xx, yU, '-ow')

                                yU, yL, yM = SplitPlotX3(xx,yy7, x0, x1)
                                plt.plot(xx, yL, '-or', xx, yM, 'or',  xx, yU, '-or')
                                '''

                                # plt.plot(xx1a,yy1a,'-o',label='02-23'); 
                                # plt.plot(xx2a,yy2a,'o',label='02-23')
                                # plt.plot(xx3a,yy3a,'-o',label='02-23')
                            else:                                         
                                plt.plot(xx,yy1,'->',label='01-02') 
                                plt.plot(xx,yy2,'-x',label='01-03') 
                                plt.plot(xx,yy3,'-o',label='12-23') 
                                plt.plot(xx,yy4,'-^',label='01-12') 
                                plt.plot(xx,yy5,'-v',label='01-23')
                                plt.plot(xx,yy6,'-<',label='02-12') 
                                plt.plot(xx,yy7,'-s',label='02-23')  

                            plt.xlim(min(omegas), max(omegas))
                            plt.xscale('log')   
                            plt.legend(); plt.grid(True)
                            plt.xlabel(r'$\omega$'); plt.ylabel(r'$\Delta~Corr$'+f'{self.infoCorr}')
                            thisTitle = (
                            f"NSoc={self._NSoc}_{self._NSocsOutCyls},Nz={self._Nz},tFin={self._tFin}"
                            #+ f",lmb={self._wlengthSoc},_hCyl={self._hCyl},pol={self._polarField},orien{self._orient}"
                            + f",lmb={self._wlengthSoc},calc={self.whatCalc[:4]},geom={self.GeomSocs[:4]}"
                            + f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}],[{self._numCylsInX},{self._numCylsInY}]" )
                            plt.title(thisTitle, fontsize = 10)
                            #plt.show()
                            if 1:                                 
                                fn = f"Corr_vsWp,sd={self._seed},NSoc={self._NSoc}_{self._NSocsOutCyls}_gauss,wlng={self._wlengthSoc}"

                                fn = fn + f"_{self._hCyl=}_3D_"
                                filePath = ChangeFileName(fn)                                
                                plt.savefig(filePath)
                                print(f"\tSaved: {filePath}")
                                plt.show()   
                             
                        print("Done parallel.\n")                        
        # endregion
               
        # end else no paral
    # end if isParallel == True:        
            #print(f"{diffsAllWpCorrs2=}")
            try:
                        hasSaveCSV = False
                        [xx, y, sInfo] = self.FinalSaveFiles(
                                    hasSaveCSV, hasCalcIPR, hasCalcElCurrentCNT, EnerTotal3D
                        )
                        print(textToShow)
                        print(sInfo)
                        y=np.array(y)
                        self.FinalPlotting(xx, y, hasCalcIPR, hasCalcElCurrentCNT)
            except Exception as e:
                        ColorPrintR("\n\t\tError: "+ str(e))
            print("\nMain: Finish calculations 3D.")
# - - - - - - - -FinalPlotting - - - - - - - - - - -
    def FinalPlotting(self, x, y, hasCalcIPR, hasCalcElCurrentCNT):
            print("\nEntering FinalPlotting:\n")
            seed = self._seed            

            xLog = np.log(x)

            from scipy.ndimage import gaussian_filter1d  # smoosing IPR vs omega
            from scipy import special

            ySmoothed = gaussian_filter1d(y, sigma=1.25 - 0.05)
            if 1:            
            # https://stackoverflow.com/questions/1735025/how-to-normalize-a-numpy-array-to-within-a-certain-range
                        y = np.array(y)  # convert list to array

                        # Rescale to [0,1]:
                        # https://www.geeksforgeeks.org/numpy-ptp-in-python/
                        yRangeBgn = np.ptp(y)  # max value – min value
                        # Syntax : ndarray.ptp(arr, axis=None, out=None)
                        # Return : Range of the array (a scalar value if axis is none) or array with range of values along specified axis.
                        yNormal = (y - np.min(y)) / yRangeBgn  #!!Range = max value – min value.

                        # https://www.geeksforgeeks.org/numpy-round_-python/
                        # The numpy.round_() is a mathematical function that rounds an array to the given number of decimals.
                        # y = np.round(y,2-1) #  <<-- round to avoid many digits

                        ySmoothed = gaussian_filter1d(yNormal, sigma=1.25 - 0.05)

                        plt.plot(np.exp(xLog), yNormal, "--o", label="data")
                        plt.plot(np.exp(xLog), ySmoothed, "-*", label="gauss")
                        if 1:
                                    ww = 1
                                    a02, b02, perr = self.FoundFitt
                                    expB02 = np.exp(b02)
                                    ColorPrintM(f"\t\t\t{a02=:.2g}, {b02=:.2g}, {expB02=:.2e}, {perr=}\n")

                                    # f2 = a02*(special.erf((xLog-bb02)/ww**2)+1);                             
                                    f2 = a02 * 0.5 * (np.tanh(np.log(x / expB02) / ww**2) + 1)
                                    fittFun = f2
                                    fittFunNormal = fittFun / np.max(fittFun)  # normal                                    
                                    plt.plot(np.exp(xLog), fittFunNormal, "-*", label="(tanh+1)/2")
                                    
                        plt.xscale("log")
            plt.title(f"Spline Curve Using gaussian_filter1d,[{self._numCylsInX},{self._numCylsInY}]", fontsize = 10)

            plt.xlabel(r"$\omega_p$")
            if hasCalcIPR == True:
                        plt.ylabel("IPR")
                        thisTitle = f"IPR vs w_p"
            if hasCalcElCurrentCNT == True:
                        plt.ylabel("Jqp_av")
                        thisTitle = f"Jqp_av vs w_p"
            
            thisTitle = (
                        thisTitle                        
                        + f",sd={seed},nSoc={self._NSoc}_{self._NSocsOutCyls},Nz={self._Nz},tF={self._tFin}"                        
                        + f",lmb={self._wlengthSoc},clc={self.whatCalc[:4]},geo={self.GeomSocs[:4]}"
                        + f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}],[{self._numCylsInX},{self._numCylsInY}]"
            )

            plt.xlabel(r"$\omega_p$")  # plotting
            if hasCalcIPR == True:
                        plt.ylabel("IPR")
            if hasCalcElCurrentCNT == True:
                        plt.ylabel("JQP_av")
            plt.title(thisTitle, fontsize = 10)
            plt.grid(True)
            plt.legend(loc="best")
            if 1:
                        if hasCalcIPR == True:
                                    fn = f"IPR vs Wp {seed=},NSoc={self._NSoc}[{self._NSocsOutCyls}]_gauss, wlmb={self._wlengthSoc}_2D_"
                        if hasCalcElCurrentCNT == True:                                     
                                    fn = f"J_av_vsWp,sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls}_gauss,wlng={self._wlengthSoc}"

                                    fn = fn + f"_{self._hCyl=}_2D_"
                                    filePath = ChangeFileName(fn)
                        filePath = ChangeFileName(fn)
                        plt.savefig(filePath)
                        print(f"\tSaved: {filePath}")
            print("\nLeaving FinalPlotting.\n")
            plt.show()
            # - - - - - - - - endFinalPlotting - - - - - - - - - - -