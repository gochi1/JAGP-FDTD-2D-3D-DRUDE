# ver. 311
the_version = "v11py_2D_10b"
## debug line 299!!


# Bit late to the punch, however you can use the shortcut
# Ctrl + Shift + M,
# which will open the problems pane.
# fdtd.readthedocs.io/en/latest/examples/01-basic-example.html

# region import
import sys
import random
# https://medium.com/towards-data-science/introducing-icecream-never-use-print-to-debug-your-python-code-again-d8f2e5719f8a
# https://github.com/gruns/icecream
from icecream import ic
from scipy import signal
#import PySimpleGUI as sg
import PySimpleGUI as sg
import matplotlib.pyplot as plt
import addcopyfighandler
from ArchFDTD_17c import Compare2, CalcPhotCurrForAllSocsSimple2, MakeLinSpaceAll, InsertPeriodicSocsInGrid,ColorLines
from ArchFDTD_17c import (
    IndexTracker,
    StrToFloatFun, CalcCcorSEM_EDOF,
    CreatePML3D, dB_map_2D_1,
    CreatePML2D,
    GenerateRandomSocs3D, PlotPhotCurrForAllSocs,
    ScrollArray3D,Plot_3x1, Cylinder,
    GenerateRandomSocsNxNz, CalcArrWithDetails, # FinalPlotting,
    GenerateCicleSocsNxNz,GenerateCicleSocs3D #,CreateOneWalledCylinder,
)
from ArchFDTD_17c import (
    WalledOneCylinder, DisplayArrCylinder,
    SaveArr3D,GridInfo,
    GenerateTwoQD,
    readDict,
    SliceFromCenter3D,
    print__Jqp,
    print__EE1,
    calcAverageArrayTime2, CalcTspSoc_all
)
from ArchFDTD_17c import (
    ColorPrintG,
    ColorPrintY,
    ColorPrintR,
    ColorPrintC,
    ColorPrintM,
    GetFieldInCylsObjects,
)
from ArchFDTD_17c import (
    SaveLists_to_columnsCSV3,
    SaveLists_to_columnsCSV4,
    SaveLists_to_columnsCSV5,
    Plot3D_1,
    timerBgn,
)
from ArchFDTD_17c import (
    calcAverage,
    Calc_JqpInCNT_vs_T,
    Calc_JqpTotal_vs_Time,
    #Calc_JqpInSingleCnt_vs_Time,
    Calc_JqpTotalAverH_vs_TimeSimple,
)
from ArchFDTD_17c import (
    printListOfSocs,
    show_images,
    RemovePMLfrom3D,
    CalcFFT2,
    ChangeFileName,
    printListOfObjects,
)
from ArchFDTD_17c import (
    VectCross,
    CalcIPR1,
    PlotPopulForAllSocs,
    PlotPolarisdForAllSocs,
    Cluster3D,
    precision_round,
    isPointSource,
)
from fdtdDrudeClass_17c import DrudeObject1  # , MetamaterialObject1
from ArchFDTD_17c import (
    CreateStrToCSV1,SplitPlotX3,
    CreateStrToCSV2,
    CreateStrToCSV3,
    CreateStrToCSV4,
    CreateStrToCSV5,
    CreateStrToCSV6,
    matchesInSourcesOld,mutchesSocList,removePlaneSocsFromList,addPlaneSocXY,addPlaneSocZY,IsPlaneSoc,IsTypeOfSoc
)

from ArchFDTD_17c import fit_func, CalcFitting, CalcCriticPlot

# from fdtd.grid import VACUUM_PERMITTIVITY,SPEED_LIGHT,VACUUM_PERMEABILITY
# from fdtd.grid import Grid, curl_H, curl_E #,SPEED_LIGHT,VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY
from fdtd.constants import mu0, eps0, c  # SPEED_LIGHT,VACUUM_PERMEABILITY
from tkinter import messagebox

import fdtd
import os
import scipy.io
import random
import numpy as np
from ODE_bgn_17c import Equation4lvl
import time
import math

import fdtd.backend as bd

fdtd.set_backend("numpy")
# endregion
#plt.style.use('ggplot') 

MU00 = mu0  # VACUUM_PERMEABILITY; #[H/m] magnetic permeability of free space
EPSILON00 = eps0  # ACUUM_PERMITTIVITY

#SPEED_LIGHT: float = 299_792_458.0  # [m/s] speed of light
SPEED_LIGHT = c
ic.configureOutput(prefix="\t\tic debug| ==> ")

ic.disable()
# ic.ensable()

#plt.style.use('ggplot') 
# - - - - class MainClass_3D - -
class MainClass_3D:
    # the_version = 'v11py_3D_10b'
    # region methods
    def __init__(
        self,
        LengthScale=1e-6,
        indRefr=1.35,
        sizeXYBgn=100,  # computing domain in xy-plane with pml
        shiftCNT=10,    # shift from the left side a first cylinder
        hCyl=50,
        ampPlaneSoc=1,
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
        # drudeEpsInfin=1, #debug
        # drudeMuInfin=1,
        cylsX=6,        #cylinders total in X direction in array
        cylsY=6,        #cylinders total in Y direction
        # drudeEpsInfinRel = #EPSILON00,
        # drudeMuInfinRel = 1 #indRefr**2 #1MU00,
        dim=3,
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
        laserFact=1e0,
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
        self._numCylsInX = cylsX
        self._numCylsInY = cylsY
        # self._drudeObject = DrudeObject()
        self._LengthScale = LengthScale
        self._indRefr = indRefr
        self._sizeBgn = sizeXYBgn
        self._sizeNz = Nz
        self._pmlBgn = 10 #int(pmlBgn)
        self._hCyl = hCyl
        self._ampPlaneSoc = (ampPlaneSoc)
        self._NSocsOutCyls = -1 #NSoc
        # # if ampPlaneSoc == 2:
        # #     verDrude = "eh"
        # # elif ampPlaneSoc == 1:
        # #     verDrude = "e"
        # # else:
        # #     verDrude = "n"
        # self._verDrude = verDrude
        self._seed = seed
        self._tFin = int(tFin)
        self._randRegim = int(randRegime)
        # verDrude = 'eh' if(verDrude==2):

        # self._verDrude = verDrude;
        self._zBgn = int(zBgn)
        # ?6i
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

        self._drudeSigmaE = drudeSigmaE
        self._drudeOmegaP = drudeOmegaP
        self._drudeGammaE = drudeGammaE
        # self._drudeEpsInfinRel = drudeEpsInfinRel

        self._drudeEpsInfinRel = indRefr**2  # debug bgn

        self._iStepC = iStepC
        # self._drudeOmegaPh = drudeOmegaPh
        self._jStepC = jStepC
        # self._drudeMuInfinRel = drudeMuInfin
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
        self._gridEnerTotal = []

        self._p_absAverT = []
        self._i_absAverT = []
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
        self._IntensZTotList = []
        self._IntenSmoothed = []
        self._IntensTotListList = []

        self._FieldEnerTotList = []
        self._FieldEnerAverTotList = []

        self._i_aXArray = []
        self._i_aYArray = []
        self._i_aZArray = []
        self._P_aXArray = []
        self._P_aYArray = []
        self._P_aZArray = []

        self._listOmegaP = []
        self._listIPR = []
        self._listLocalis = []
        self._list_JqpTotal = []
        self._list_JqpTotalAver = []
        self._t2ListList = []

        # self._omegas = []

        self._omegaA = omegaA
        if self._isDebug == True:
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
        # s2 = f'sd={self._seed}ind={self._indRefr}lf={self._ampLaserSoc}wa={self._omegaA}shf={spaceShift}NSocs={self._NSoc}cyl={self._numCylsInX}'
        s2 = f"sd={self._seed}ind={self._indRefr}hCyl={self._hCyl}wa={self._omegaA}shf={spaceShift}NSocs={self._NSoc}cyl={self._numCylsInX}" \
            + f",pln={regPlaneSoc}[{self._ampPlaneSoc:.2e}]"
        self._fNameClass = s1 + s2

        self._fNameClass += "_" + str(self._dim) + "D"
        self._PlotPopulForAllSocs = []
        self._PlotPolarisdForAllSocs = []
        # self._shftSun10 = self._pmlBgn + 5 #1*self._diamExt
        # self._shftSun10 = self._pmlBgn + self._diamExt #OK

        self._shftSun10 = 0  # debug!!??

        self._regPlaneSoc = regPlaneSoc

        self._polarField, self._orient = "*", "*"
        if regPlaneSoc == 1: #front propagates (k vector || x) and along x, position of front depends only on x and does not depennds on y,z
            self._polarField, self._orient = "y", "x"
        elif regPlaneSoc == 2: #front propagates (k vector || z) and along z, position of front depends only on z and does not depennds on y,x
            self._polarField, self._orient = "y", "z"
        # else:
        #     self._regPlaneSoc = regPlaneSoc

        # - - - - - - - various params - - - - - - - - - - - -  - - - - -
        ColorPrintM(f"\n 3D: {geomSocInfo=}\n")
        self.strGeomSocInfoArr = strGeomSocInfo = geomSocInfo.split(',')
        numInfo = len(strGeomSocInfo)
        #strGeomSocInfo = geomSocInfo.split(',')
        self.GeomSocsName = strGeomSocInfo[0]
        self.GeomSocsPar = float (strGeomSocInfo[1])

        self._NSocsOutCyls = -1
        #self._hasCalcIPR = True
        self._hasCalcIPR = False
        self._hasCalcElCurrentCNT = not self._hasCalcIPR

        self._useRandSocs = self.GeomSocsName == "RandSocs"
        self._usePeriodicSocs = (self.GeomSocsName == "PeriodicSocs")
        self._useRandCylSocs = self.GeomSocsName == "RandCylSocs"
        self._useCassiniSocs = self.GeomSocsName == "CassiniSocs"
        self._displCassini = 0
        #self._useSocsInCyls = True
        #self._useSocsInCyls = False
        self._useSocsInCyls = True # <---cicle distribution of socs on cyl surface
        #self._useSocsInCyls = False # <---random distribution of socs

        self.isSocsOnlyOut_CNT = True
        #self.isSocsOnlyOut_CNT = False
        # - - - - - - -

        self._InitN0 = 1e-3; self._InitN1 = self._InitN2 = 2e-3
        self._InitN3 = 0.995 #OK
        self._omegas = []
        self._fittingRes = []
        #self._InitN3 = 1e-3 #debug
        ColorPrintM(f"Init populations 3D: {self._InitN0=},{self._InitN1=},{self._InitN2=},{self._InitN3=}")

        self.isGcCollect = True
        self.diffsAllWpCorrs = []
        #self.isGcCollect = False
# - - - - use only in command-line without GUI! - - -
        #self.isUseFuturePool = True #with prigressbar panel
        self.isUseFuturePool = False #without prigressbar panel        
        self.infoCorr="_3d--"
        self.isShowVisual  = animFld
        self.widthExtPump = widthExtPump #!!??  
    # - - - - - - - end __init - - -

    # - - - - - - - CreateWalledCylinders- - - - - - - - - - - - - - -
    def CreateWalledCylinders(
        self, grid, lenObj, indRefr, info, isDrude=False
    ) -> tuple[fdtd.Grid, str]:
        print("Entering CreateWalledCylinders:")
        nSystemSize = grid.Nx + 0 * 2 * 20
        nSystemCenter = int(nSystemSize / 2)
        pmlWidth = self._pmlBgn
        diamCyl = self._diamExt
        # hCyl = grid.Nz-2*pmlWidth
        hCyl = int(self._hCyl)  # OK

        NSoc = self._NSoc

        # hasDebugOmegaA = True
        hasDebugOmegaA = False
        if hasDebugOmegaA:  #!!debug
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
        else:
            ColorPrintG(f"\n\t {hasDebugOmegaA=} --> {self._omegaA=:0.3}")
        isPointSoc = True
        periodSoc = self._wlengthSoc / 3e8

        if 1:
            period = periodSoc
        else:  # debug
            period = 1550e-9 / (3e8)
        if self._isAllowCenter == True:
            if isPointSoc == True:  # put soc. in the center
                grid[
                    nSystemCenter, nSystemCenter, nSystemCenter * 1 - 1
                ] = fdtd.PointSource(period=periodSoc, name="pntsoc in center")
            else:
                grid[
                    nSystemCenter, nSystemCenter, pmlWidth : nSystemSize - 2 * pmlWidth
                ] = fdtd.LineSource(period=periodSoc, name="lineSource in center")
        x = y = np.linspace(-1, 1, diamCyl)
        X, Y = np.meshgrid(x, y)
        width = self._width
        conductivityExt = self._drudeSigmaE
        print(f"diamCyl={diamCyl:.3g},hCyl={hCyl:.3g},width={width:.3g}")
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

        if 0:  # is debug, do not use, generate wrong outpu!
            # iStep=12; jStep=12 #debug
            # iStep=13; jStep=13 #debug
            iStep = lenObj + 2
            jStep = lenObj + 2  # debug
            n6 = int(
                (grid.Nx - (pmlWidth + 1)) / iStep
            )  # how many cylinters in comp.area?
        else:  # OK, use only that!
            # iStep = 15; jStep = 15 #OK
            # n6 = 6
            iStep = self._iStepC
            jStep = self._jStepC  # debug!
            n6 = self._numCylsInX
        print(f"Use {n6}x{n6} array CNT, iStep={iStep}")

        self._fName = self._fNameClass + "cyl" + str(n6)
        permittivity = np.ones((1 * diamCyl, 1 * diamCyl, hCyl, 3)) + circle_mask[
            :, :, None, None
        ] * circle_mask2[:, :, None, None] * (
            indRefr**2 - 1
        )  # debug?

        nx, ny, nz, nu = np.shape(permittivity)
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
                    #  grid[ii0+i3*iStep : ii1+i3*iStep,   jj0+j3*jStep : jj1+j3*jStep, pmlWidth:grid.Nz-pmlWidth] = \
                    #     DrudeObject1(tupleE=tupleESubsystem
                    #         , tupleH=tupleHSubsystem, permittivity=permittivity
                    #         , conductivity=conductivityExt, plasmaFrequencyE=self._drudeOmegaP
                    #         , grid=grid, name="DrudeObject1.cylinder: " + str(i3)+str(j3)
                    #     )
                    drudeSigmaE = self._drudeSigmaE
                    drudeOmegaPe = self._drudeOmegaP
                    drudeGammaE = self._drudeGammaE
                    drudeRelEpsInfin = permittivity**2

                    tupleDrudeESubsystem = tuple(
                        (drudeSigmaE, drudeOmegaPe, drudeGammaE, drudeRelEpsInfin)
                    )

                    # grid[int((n100+n70-sftX)/n5) : int((n100+n100+n70-sftX)/n5), int((n100-sftY)/n5): int((n100+n100-sftY)/n5), int((n100-sftZ)/n5): int((n100+n100-sftZ)/n5)]  \
                    # grid[int(ii0+i3*iStep) : int(ii1+i3*iStep),   int(jj0+j3*jStep) : int(jj1+j3*jStep), pmlWidth:grid.Nz-pmlWidth] = \
                    grid[
                        int(ii0 + i3 * iStep) : int(ii1 + i3 * iStep),
                        int(jj0 + j3 * jStep) : int(jj1 + j3 * jStep),
                        pmlWidth : hCyl + pmlWidth,
                    ] = DrudeObject1(
                        tupleE=tupleDrudeESubsystem,
                        permittivity=permittivity,
                        grid=grid,
                        name="DrudeObject1.cylinder: " + str(i3) + str(j3),
                    )
                    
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

        # if 1:
        #     cmap = plt.get_cmap('rainbow')
        #     fig = plt.figure()
        #     ax = fig.add_subplot(111, projection='3d')

        #     np.random.seed(5)

        #     h = nz
        #     #h = np.random.rand(1,2) * 10
        #     #ni, nj = 5-2, 5 
        #     ni, nj = n6, n6 

        #     sz = nx
        #     rad = diamCyl/2 
        #     rad = sz/21
        #     stpI = sz/ (ni+1)
        #     stpJ = sz/ (nj+1)

        #     for i in range(ni):    
        #         for j in range(nj):       
        #             color = np.random.rand(3+0,)
        #             x, y = stpI*i, stpJ*j                    
        #             x0, y0, z0 = Cylinder(rad, x,y,h)
        #             X, Z = np.meshgrid(x0, z0)
        #             Y, _ = np.meshgrid(y0, z0)
        #             color = "Blue"
        #             ax.plot_surface(X, Y, Z,  color=color)

        #     ax.set_xlabel('X')
        #     ax.set_ylabel('Y')
        #     ax.set_zlabel('Z')
        #     ax.set_title(f'Periodic cylinders, {h=}, {ni=}, {nj=}, {sz=}, {rad=:.3}')

        #     plt.show()

        if 0:
            #self.DisplayArrCylinder() # for not show for different Wp
            DisplayArrCylinder(self._diamExt, int(self._hCyl), self._numCylsInX, self._sizeBgn)



        socInfo = "T" if isPointSoc == True else "F"
        infoGeneral3D = f"Energy: NSoc={NSoc},nEx={indRefr},dEx={diamCyl},pntSc={socInfo}"  #',t={tFin}'
        print("Leaving CreateWalledCylinders.")
        return [grid, infoGeneral3D]
    
    # - - - - - - - CreateOneWalledCylinder- - - - - - - - - - - - - - -
    def CreateOneWalledCylinder(
        self, grid, lenObj, indRefr, info, isDrude=False
    ) -> tuple[fdtd.Grid, str]:
        print("Entering CreateOneWalledCylinder:")
        nSystemSize = grid.Nx + 0 * 2 * 20
        nSystemCenter = int(nSystemSize / 2)
        pmlWidth = self._pmlBgn
        diamCyl = self._diamExt
        # hCyl = grid.Nz-2*pmlWidth
        hCyl = int(self._hCyl)  # OK

        NSoc = self._NSoc

        # hasDebugOmegaA = True
        hasDebugOmegaA = False
        if hasDebugOmegaA:  #!!debug

            lambda0 = self._wlengthSoc * self._LengthScale
            freq = SPEED_LIGHT / lambda0
            w_a_Dim = freq
            w_aDimLess = w_a_Dim * lambda0 / SPEED_LIGHT

            # w_a_Tmp = 2*np.pi/self._wlengthSoc
            self._omegaA = w_aDimLess
            ColorPrintR(
                f"\n\t {hasDebugOmegaA=} --> self._omegaA = w_aDimLess={w_aDimLess:0.3}"
            )
        else:
            ColorPrintG(f"\n\t {hasDebugOmegaA=} --> {self._omegaA=:0.3}")
        isPointSoc = True
        periodSoc = self._wlengthSoc / 3e8

        if 1:
            period = periodSoc
        else:  # debug
            period = 1550e-9 / (3e8)
        if self._isAllowCenter == True:
            if isPointSoc == True:  # put soc. in the center
                grid[
                    nSystemCenter, nSystemCenter, nSystemCenter * 1 - 1
                ] = fdtd.PointSource(period=periodSoc, name="pntsoc in center")
            else:
                grid[
                    nSystemCenter, nSystemCenter, pmlWidth : nSystemSize - 2 * pmlWidth
                ] = fdtd.LineSource(period=periodSoc, name="lineSource in center")
        x = y = np.linspace(-1, 1, diamCyl)
        X, Y = np.meshgrid(x, y)
        width = self._width
        conductivityExt = self._drudeSigmaE
        print(f"diamCyl={diamCyl:.3g},hCyl={hCyl:.3g},width={width:.3g}")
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

        if 0:  # is debug, do not use, generate wrong outpu!
            # iStep=12; jStep=12 #debug
            # iStep=13; jStep=13 #debug
            iStep = lenObj + 2
            jStep = lenObj + 2  # debug
            n6 = int(
                (grid.Nx - (pmlWidth + 1)) / iStep
            )  # how many cylinters in comp.area?
        else:  # OK, use only that!
            # iStep = 15; jStep = 15 #OK
            # n6 = 6
            iStep = self._iStepC
            jStep = self._jStepC  # debug!
            n6 = self._numCylsInX
        print(f"Use {n6}x{n6} array CNT, iStep={iStep}")

        self._fName = self._fNameClass + "cyl" + str(n6)
        permittivity = np.ones((1 * diamCyl, 1 * diamCyl, hCyl, 3)) + circle_mask[
            :, :, None, None
        ] * circle_mask2[:, :, None, None] * (
            indRefr**2 - 1
        )  # debug?

        nx, ny, nz, nu = np.shape(permittivity)
        #nx, ny, nz, nu = 1,1,1,1

        #if 1:
        for i in range(1, nx - 1):
            for j in range(1, ny - 1):  # average of refr.index on space
                for k in range(1, nz - 1):  # average of refr.index on space
                    for u in range(1, nu - 1):  # average of refr.index on space
                        #i,j,k,u = int(nx/2),int(ny/2),int(nz/2),int(nu/2),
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
        if 0:
                i3,j3 = 1,1
        for i3 in range(n6):
            for j3 in range(n6):
                if isDrude == True:
                    #  grid[ii0+i3*iStep : ii1+i3*iStep,   jj0+j3*jStep : jj1+j3*jStep, pmlWidth:grid.Nz-pmlWidth] = \
                    #     DrudeObject1(tupleE=tupleESubsystem
                    #         , tupleH=tupleHSubsystem, permittivity=permittivity
                    #         , conductivity=conductivityExt, plasmaFrequencyE=self._drudeOmegaP
                    #         , grid=grid, name="DrudeObject1.cylinder: " + str(i3)+str(j3)
                    #     )
                    drudeSigmaE = self._drudeSigmaE
                    drudeOmegaPe = self._drudeOmegaP
                    drudeGammaE = self._drudeGammaE
                    drudeRelEpsInfin = permittivity**2

                    tupleDrudeESubsystem = tuple(
                        (drudeSigmaE, drudeOmegaPe, drudeGammaE, drudeRelEpsInfin)
                    )

                    # grid[int((n100+n70-sftX)/n5) : int((n100+n100+n70-sftX)/n5), int((n100-sftY)/n5): int((n100+n100-sftY)/n5), int((n100-sftZ)/n5): int((n100+n100-sftZ)/n5)]  \
                    # grid[int(ii0+i3*iStep) : int(ii1+i3*iStep),   int(jj0+j3*jStep) : int(jj1+j3*jStep), pmlWidth:grid.Nz-pmlWidth] = \
                    grid[#i,j,
                        int(ii0 + i3 * iStep) : int(ii1 + i3 * iStep),
                        int(jj0 + j3 * jStep) : int(jj1 + j3 * jStep),
                        pmlWidth : hCyl + pmlWidth,
                    ] = DrudeObject1(
                        tupleE=tupleDrudeESubsystem,
                        permittivity=permittivity,
                        grid=grid,
                        name="DrudeObject1.cylinder: " + str(i3) + str(j3),
                    )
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
        infoGeneral3D = f"Energy: NSoc={NSoc},nEx={indRefr},dEx={diamCyl},pntSc={socInfo}"  #',t={tFin}'
        print("Leaving CreateWalledCylinders.")
        return [grid, infoGeneral3D]



    # - - - - - - - end CreateWalledCylinders- - - - - - - - - - - - - - -

    # endregion
    # - - - - - - - - - - MainClassCalcFDTD_3D- - - - - - - - - - - - -
    def MainClassCalcFDTD_3D(self):
        print("\n--->\n" + self.ToString() + "<---\n")
        start_time = time.time()
        import numpy as np
        import matplotlib.pyplot as plt

        np.random.seed(self._seed)

        # OneMicron = 1e-6
        # WAVELENGTH = OneMicron #1.55*OneMicron #1550e-9  #1550 nm = 1.55 um = 1.55 1*OneMicronm
        LengthScale = self._LengthScale
        SPEED_LIGHT: float = 299_792_458.0  # [m/s] speed of light

        indRefr = self._indRefr  # 1.15+0*0.3
        sizeXYBgn = self._sizeBgn

        N = int(sizeXYBgn)  # 100
        # nnz = int(N/2)+1
        # #nnz = N
        # # nnz = N-1
        # nnz = 40
        Nz = int(self._Nz)
        grid = fdtd.Grid(  # in meters
            (N, N, Nz),
            # grid_spacing=0.05 * WAVELENGTH,
            grid_spacing=0.1 * LengthScale,
            permittivity=1.0,
            permeability=1.0,
        )  # grid

        ColorPrintC(f"{grid.Nx=},{ grid.Ny=}, {grid.Nz=}")
        # tmp = grid.inverse_permittivity[1,1,1,1]
        # boundaries
        pmlWidth = self._pmlBgn
        grid = CreatePML3D(grid, pmlWidth)  # ---> grid

        # - - - - - - start - - - - - - - -
        ColorPrintC(f"Nx={grid.Nx}, Ny={grid.Ny}, Nz={grid.Nz}")
        # nxPos0 = self._hCyl*grid.Nx/10
        # nyPos0 = grid.Ny/10/2
        # nzPos0 = 1.005*grid.Nz/10/2
        # x0 = nxPos0*LengthScale; y0 = nyPos0*LengthScale; z0 = nzPos0*LengthScale; # um
        # periodTime = LengthScale / SPEED_LIGHT #!!!OK  #1e-6*1e-8=1e-14 sec--> 1THz !?

        ColorPrintY("Generate nano-structure...")
        NSoc = self._NSoc  # 150*0 # soucers number

        if 0:  #!!debug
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
            ColorPrintR(f"\n\t debug--> self._omegaA = w_aDimLess={w_aDimLess:0.3}")
        else:
            ColorPrintG(f"\n\t nodebug--> self._omegaA = {self._omegaA:0.3}")
        periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT
        # T=lambda/c, k=omega/c, lambda=2pi/k, 2pi*k=1/lambda=2pi*omega/c = f/c, c/lambda=f; T=1/f=lambda/c

#         if 0:
#             if 0:
#                 print(grid.sources)
#                 grid.sources = removePlaneSocsFromList(grid.sources, fdtd.PlaneSource) #, info="PlaneSource")
#                 print(grid.sources)
#             self._nSocPlane = 1

        #self.SimpleCalcJqp(omegaP=self._drudeOmegaP, isShowPermitt=True)  # Plot strached, change self._drudeOmegaP !!!
        self.PlotPermittivityInPlane()

        # if self._regPlaneSoc>0:
        #     self.CreateSunPlaneSoc(grid)

        ColorPrintY("Generate sources...")
        ColorPrintG(
            f"{NSoc=}, lengthSoc={self._wlengthSoc*self._LengthScale:.3}m, f = {SPEED_LIGHT/(self._wlengthSoc*self._LengthScale)*1e-14:.3}THz, periodSoc={periodSoc:.3}sec"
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
        #     (grid, NSoc) = 3D(NSouce = NSoc, grid = grid, periodSoc=periodSoc, seed = seed0)
        # print(f'At t=0 the number of random sources={len(grid.sources)}.')

        # region Generate nano structure
        geom = self._Nz
        tFin = self._tFin
        infoGeneral3D = ""
        # [grid, NSoc] = self.CreateStructAndSocs(grid, NSoc, indRefr, periodSoc)
        # [grid, NSoc] = self.CreateStructAndSocs(grid, NSoc, indRefr, periodSoc, nSunSocs=0)
        [grid, NSoc] = self.CreateStructAndSocs(
            grid, NSoc, indRefr, periodSoc
        )

        # endregion

        # print(grid)

        #GridInfo(grid, isShowSocs=True)
        GridInfo(grid, isShowSocs=False)
        # printListOfSocs(grid, 'Initially sources')
        # printListOfObjects(grid, 'Initially objects')
        tFin = self._tFin
        infoGeneral3D += f",t={tFin},{self._polarField},{self._orient}"
        tAll = range(0, tFin + 1)  # 0, 1, 2
        tOff = self._tOff
        ColorPrintC(f"\t\tAt t=0 the number of sources={len(grid.sources)}, tOff={tOff}.")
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

            equation4lvl = Equation4lvl(yParams)  # calc.population N0...N3
            print(equation4lvl.ToString())
            # print(equation4lvl.ToString())

            # region yInitArray
            nSocs = len(grid.sources)
            yInitArray = np.zeros((16, nSocs))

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

            IntensAverTotList = (
                []
            )  # ; IntensAverXArray=[]; IntensAverYArray=[]; IntensAverZArray=[];

            FieldEnerTotList = []
            FieldEnerAverTotList = []
            IntensTotList = []
            IntensXList = []  # ; IntensYList = []; IntensZList = [];
            # FieldEzTotList
            listFieldInCylsAllTimes = []
            FieldEzTotList = []

            # N0Curr_list = []; N1Curr_list = []; N2Curr_list = []; N3Curr_list = []
            N0Sum_list = []
            N1Sum_list = []
            N2Sum_list = []
            N3Sum_list = []

            # P_aXCurr_list = []; P_aYCurr_list = []; P_aZCurr_list = [];
            # i_aXCurr_list = []; i_aYCurr_list = []; i_aZCurr_list = [];

            P_aXSum_list = []
            P_aYSum_list = []
            P_aZSum_list = []
            
            #photoCurr_aXSum_list = []
            i_aXSum_list = []
            i_aYSum_list = []
            i_aZSum_list = []

            tFin_list = [0]
            soc0 = grid.sources[0]
            periodSoc = soc0.period
            # freqSoc0=soc0.frequency
            freqSoc0 = 1 / soc0.period

            ColorPrintG(
                f"\tDimLess_parameter = f*L/c={freqSoc0*self._LengthScale/SPEED_LIGHT:0.3}"
            )

            socsInGrid=0
            coordinates = []  # show cluster of socs
            for i in range(nSocs):
                # if type(grid.sources[i]) is fdtd.sources.PointSource:
                if isPointSource(grid, i):
                    socsInGrid += 1
                    coordinates.append(
                        [grid.sources[i].x, grid.sources[i].y, grid.sources[i].z]
                    )


            averCoord = np.average(coordinates, axis=0)
            print(f"Center of mass = {averCoord}")

            if 1:
                xClustPlot, yClustPlot, zClustPlot = CalcTspSoc_all(grid.sources, socsInGrid)
                # fig = plt.figure()
                # ax = fig.add_subplot(111, projection='3d')
                # ax.plot(xClustPlot, yClustPlot, zClustPlot)
                # plt.show()
            '''
            https://stackoverflow.com/questions/45313176/what-are-noisy-samples-in-scikits-dbscan-clustering-algorithm
            What are noisy samples in Scikit's DBSCAN clustering algorithm?

These are not exactly part of a cluster. They are simply points that do not belong to any clusters 
and can be "ignored" to some extent.

Remember, DBSCAN stands for "Density-Based Spatial Clustering of Applications with Noise." DBSCAN checks 
to make sure a point has enough neighbors within a specified range to classify the points into the clusters.

But what happens to the points that do not meet the criteria for falling into any of the main clusters? 
What if a point does not have enough neighbors within the specified radius to be considered part of a cluster? 
These are the points that are given the cluster label of -1 and are considered noise.
            '''
            Cluster3D(
                coordinates,
                23 + 1, #OK, eps
                #0.5,
                #45,
                #1e-9,
                #f"plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc},$\omega_p$={self._drudeOmegaP:.1E}",
                #f"plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc},w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}",
                f"{socsInGrid=}, w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}",
                xClustPlot, yClustPlot, zClustPlot
            )  # int(grid.Nx/4)) #23+1)

            # if 1:
            #     xClustPlot, yClustPlot, zClustPlot = CalcTspSoc_all(grid.sources, socsInGrid)
            #     fig = plt.figure()
            #     ax = fig.add_subplot(111, projection='3d')
            #     ax.plot(xClustPlot, yClustPlot, zClustPlot)
            #     plt.show()
            
            # JqpMax_List=[]; JqpMaxAver_List=[]
            # JqpMin_List=[]; JqpMinAver_List=[]

            # JqpInSingleCnt_List=[]; JqpInSingleCntAver_List=[]
            JqpTotal_List = []
            JqpTotalAver_List = []

            nmbCntShow_jqp = 5  # 18 #5 #int(36/2)
            print(f"{nmbCntShow_jqp =}")

            if 1:
                sg.theme('Dark Red')
                BAR_MAX = tFin
                # layout the Window
                layout = [[sg.Text(f'{self.strGeomSocInfoArr}, {socsInGrid=}, {tFin=}')],
                        [sg.ProgressBar(BAR_MAX, orientation='h', size=(30+10,20), key='-PROG-')],
                        [sg.Cancel()]]

                # create the Window
                winProgBar = sg.Window(f'3D wP={self._drudeOmegaP:.1e},wdthPmp={self.widthExtPump:0.1e},pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]'
                                       , layout)

            isShowVisual = self.isShowVisual 

            if isShowVisual == True:
                simfolder = grid.save_simulation("FDTD_Bgn")  # initializing environment to save simulation data
                print(simfolder)
                #WriteDynamicsBgn(grid,simfolder)
                #mlt0=2.751
                #mlt0=1.751
                mlt0=1.1
                nPml = int(mlt0*self._pmlBgn); nX = self._sizeBgn; nY=nX 
                grid[nPml:(nX-nPml), nPml:(nY-nPml), self._zBgn] = fdtd.BlockDetector(name="detector")
                #nPml = 30-6 #debug
                # nPml = 30+6 #debug
                #grid[nPml:(nX-nPml), nPml:(nY-nPml), 0] = fdtd.BlockDetector(name="detector")


            for i, timeCurrent in enumerate(tAll):

                event, values = winProgBar.read(timeout=10)
                if event == 'Cancel' or event == sg.WIN_CLOSED:
                    break
                    # update bar with loop value +1 so that bar eventually reaches the maximum
                winProgBar['-PROG-'].update(i+1)


                # for all the grid!!!:
                #!!!
                grid.step()  # !-->> that is grid.update_E();  grid.update_H(); grid.time_steps_passed += 1
                #!!!
                if isShowVisual == True:
                    #grid.visualize(z=self._zBgn, animate=True, index=i, save=True, folder=simfolder)
                    grid.visualize(z=self._zBgn, animate=True, index=i, save=True, folder=simfolder)
                    txtAux1 = f"{i=:3.0f},w_p={self._drudeOmegaP:.1E},[{self._numCylsInX}"
                    txtAux2 = f",{self._numCylsInY}],nEx={self._indRefr},dEx={self._diamExt}"
                    txtAux = txtAux1+txtAux2
                    plt.title(txtAux, fontsize=10)
                    print(txtAux,end="\r")
                
                socCurrentPowerList = []
                t0 = tInit
                tFin = timeCurrent
                tStepODE = 0.01
                print(
                    f"grid.step()--> time_steps_passed={grid.time_steps_passed}, t0=tInit={t0}--> tFin=timeCurrent={timeCurrent}, wP={self._drudeOmegaP:.3e}    ",
                    end="\r",
                )
                # print(f'tFin=timeCurrent={timeCurrent}, t0=tInit={t0}')

                tFin_list.append(timeCurrent - 0)
                if len(tFin_list) > 3 - 2 + 0:
                    tFin_list.remove(tFin_list[0])
                # t0 = tInit; tFin = timeCurrent; tStepODE = 0.01
                # printListOfSocs(grid, f'timeCurrent={timeCurrent}')
                if 1:
                    tIntern1 = self.CalcFieldInSocPos(
                        grid,
                        nSocs,
                        yInitArray,
                        timeCurrent,
                        equation4lvl,
                        tStepODE,
                        N0Sum_list,
                        N1Sum_list,
                        N2Sum_list,
                        N3Sum_list,
                        P_aXSum_list,
                        P_aYSum_list,
                        P_aZSum_list,
                        # photoCurr_aXSum_list,
                        i_aXSum_list,
                        i_aYSum_list,
                        i_aZSum_list,
                        socCurrentPowerList,
                        tOff,
                        t0,
                        tFin,
                    )

                    #factor = 1e-0
                    # printListOfSocs(grid, f'Partial final, timeCurrent={timeCurrent}')
                    # printListOfSocs(grid, f'Before modify Partial final, timeCurrent={timeCurrent}')
                    self.ModifyAmplOfSocs(
                        grid,
                        periodSoc,
                        #factor=factor,
                        socCurrentPowerList=socCurrentPowerList,
                        freq=freqSoc0,
                    )
                    # printListOfSocs(grid, f'After modify Partial final, timeCurrent={timeCurrent}')

                    Ex = grid.E[:, :, :, 0]
                    Ey = grid.E[:, :, :, 1]
                    Ez = grid.E[:, :, :, 2]
                    Hx = grid.H[:, :, :, 0]
                    Hy = grid.H[:, :, :, 1]
                    Hz = grid.H[:, :, :, 2]

                    self._ex = Ex
                    self._ey = Ey
                    self._ez = Ez
                    # to use in CalcSurfaceAverIntensTotal
                    self._hx = Hx
                    self._hy = Hy
                    self._hz = Hz

                    FieldEzTotList.append(Ez)

                    if 1:  # OK, for Nz=Nx=Ny
                        # change self._intensTot0...
                        [
                            IntensAverTot,
                            IntensAverX,
                            IntensAverY,
                            IntensAverZ,
                        ] = self.CalcSurfaceAverIntensTotal(timeCurrent)

                        # !!! Important! Here is modifyed/changed in CalcSurfaceAverIntensTotal the follows!!!
                        # ! self._intensTot += IntensTot #accumulating:
                        # ! self._intensTotX += IntensX
                        # ! self._intensTotY += IntensY
                        # ! self._intensTotZ += IntensZ
                    # Ex0 = SliceFromCenter3D(Ex, self._pmlBgn); Hx0 = SliceFromCenter3D(Hx, self._pmlBgn)
                    # Ey0 = SliceFromCenter3D(Ey, self._pmlBgn); Hy0 = SliceFromCenter3D(Hy, self._pmlBgn)
                    # Ez0 = SliceFromCenter3D(Ez, self._pmlBgn); Hz0 = SliceFromCenter3D(Hz, self._pmlBgn)
                    # gridEnerTotal = bd.sum((Ex0 ** 2 +Ey0 ** 2 +Ez0 ** 2) +(Hx0 ** 2 +Hy0 ** 2 +Hz0 ** 2), -1) #density of grid.grid_energy

                    gridEnerTotal = bd.sum(
                        grid.E**2 + grid.H**2, -1
                    )  # density of grid.grid_energy   for time = timeCurrent
                    # gridEnerTotal = gridEner  # [array] energy total for entries of the grid

                    # IntensTotList.append(gridEnerTotal.sum()) # scalar, energy total sum energies for all the entries of the grid

                    FieldEnerTotList.append(
                        gridEnerTotal.sum()
                    )  # scalar, energy total sum energies for all the entries of the grid
                    # def calcAverage(lst,timeCurrent):
                    #     res = sum(lst) / timeCurrent if timeCurrent>0 else 1
                    #     return res

                    gridEnerAverTotal = calcAverage(FieldEnerTotList, timeCurrent)
                    FieldEnerAverTotList.append(gridEnerAverTotal)
                    # - - - -
                    IntensTotList.append(
                        gridEnerTotal.sum()
                    )  # scalar, energy total sum energies for all the entries of the grid
                    IntensAverTotList.append(gridEnerAverTotal)  #
                    if 0:  # (gridEnerAverTotal>1):
                        ColorPrintC(
                            f"\n\t{timeCurrent=:.3f}, {gridEnerAverTotal=:.3E}, omegaA={self._omegaA} ==>> "
                        )
                        answer = messagebox.askokcancel(
                            "Question",
                            f"{gridEnerAverTotal=:.3E}. Do you want to continue?",
                        )
                        if answer == False:
                            # sys.exit("\nExit Main.\n")
                            return
                    # IntensAverXArray
                    # IntensTotList.append(self._intensTot);
                    IntensXList.append(self._intensTotX)

                    if 1:
                        # Calc_JqpInSingleCnt_vs_Time(grid, JqpInSingleCnt_List, JqpInSingleCntAver_List, timeCurrent, nmbCntShow_jqp) #, tMax, nPoints, gamma, listField3D):
                        # Calc_JqpInCNT_vs_T(grid, nmbCntShow_jqp, JqpMax_List, JqpMaxAver_List, JqpMin_List, JqpMinAver_List, timeCurrent)
                        # Calc_JqpTotal_vs_Time(grid, JqpTotal_List, JqpTotalAver_List, timeCurrent)

                        """average over  spatial length (Nz) or height h for all Cnts:
                        change JqpTotal_List, JqpTotalAver_List
                        """
                        Calc_JqpTotalAverH_vs_TimeSimple(
                            grid, JqpTotal_List, JqpTotalAver_List, timeCurrent
                        )  # change back JqpTotal_List, JqpTotalAver_List !!
                    tInit = timeCurrent
            # - - - end loop for i,timeCurrent - - - - - - - - - - - - - - - - - - - - - -- - - - - - - - - - - - - - - - - -- - - - - -- - - - - -- - - - - -
            if isShowVisual == True:
                grid.save_data()  # saving detector readings   
                print("grid.save_data() --> Done2") 

                df = np.load(os.path.join(simfolder, "detector_readings.npz"))
                print("np.load(os.path.join(simfolder... --> Done2")
                #fdtd.dB_map_2D(df["detector (E)"])
                import warnings; warnings.filterwarnings("ignore") # TODO: fix plot_detection to prevent warnings
                dB_map_2D_1(df["detector (E)"], ttl=f"zBgn={self._zBgn},w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}"
                            +f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]")
                print("fdtd.dB_map_2D(df --> Done2") 

                print("plt Show wait --> wait...") 
                plt.show() 
                print("show fdtd.dB_map_2D(df --> Done2")
            winProgBar.close()

            # - - - - Plot N and P forAllSocs- -
            if self._choiseOfRegime == "Save multi plots 3D png":
                AllPlotsPopul = PlotPopulForAllSocs(
                    nSocs,
                    N0Sum_list,
                    N1Sum_list,
                    N2Sum_list,
                    N3Sum_list,
                    tAll,
                    tIntern1,
                    #self._ampLaserSoc,
                    self._fName,
                    isShow=False
                )
                # self._N0Sum_list =  N0Sum_list; self._N1Sum_list =  N1Sum_list; self._N2Sum_list =  N2Sum_list; self._N3Sum_list =  N3Sum_list;
                AllPlotsPolariz = PlotPolarisdForAllSocs(
                    nSocs,
                    P_aXSum_list,
                    P_aYSum_list,
                    P_aZSum_list,
                    tAll,
                    tIntern1,
                    #self._ampLaserSoc,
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

                self._PlotPopulForAllSocs = AllPlotsPopul
                self._PlotPolarisdForAllSocs = AllPlotsPolariz
                self._PlotPhotCurrForAllSocs = AllPlotsPhotCurr
            else:
                ColorPrintR("\n!Is not chosen Save multi plots 3D png!\n")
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
            # listFieldInCyls = []

            kk = 0  # odd init j souce
            # kk = 1 # even j
            stp = self._NSocsOutCyls
            print(f"\ninit kk={kk}")

            for _ in range(max(tAll) + 0):  # len(tIntern1)/2)):
                N0ListPlt.extend(N0Sum_list[kk])
                N1ListPlt.extend(N1Sum_list[kk])
                N2ListPlt.extend(N2Sum_list[kk])
                N3ListPlt.extend(N3Sum_list[kk])

                P_axListPlt.extend(P_aXSum_list[kk])
                P_ayListPlt.extend(P_aYSum_list[kk])
                P_azListPlt.extend(P_aZSum_list[kk])

                #i_axListPlt.extend(photoCurr_aXSum_list[kk])
                i_axListPlt.extend(i_aXSum_list[kk])
                i_ayListPlt.extend(i_aYSum_list[kk])
                i_azListPlt.extend(i_aZSum_list[kk])
                # kk += nSocs
                kk += stp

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
                # plt.title(f'JqpMax_List({nmbCntShow_jqp}) vs time, '+f', l={self._ampLaserSoc}, wa={self._omegaA}', fontsize = 12)
                plt.title(
                    f"Jqp_Tot vs t, "
                    #+ f"$\omega_p$={self._drudeOmegaP:.1E},plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e},{self._polarField},{self._orient}",
                    + f"w_p={self._drudeOmegaP:.1E},plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e},{self._polarField},{self._orient}",
                    #+ f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]",
                    fontsize=10,
                )
                plt.legend(["Jqp_Tot", "<Jqp_Tot>"])
                plt.show()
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
            )  # OK
            # plt.plot(tIntern1[:ll3], N0Sum_list[2,:], tIntern1a, N1Sum_list[2], tIntern1a, N2Sum_list[2],tIntern1a, N3Sum_list[2]) #debug for 2 soc

            # N0Sum_list
            plt.xlabel("t [time]")
            plt.ylabel("N0, N1, N2, N3")
            # plt.title(f'N0ListPlt... Population vs time, '+f', l={self._ampLaserSoc}, wa={self._omegaA}', fontsize = 12)
            plt.title(
                f"N0ListPlt... Population vs time, "
                + f",plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e}, wa={self._omegaA},{self._polarField},{self._orient}",
                #+ f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]",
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

            # p_absAverT = []
            # i_absAverT = []
            if 1:  # plot Polarization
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
                
                print("Calc.calcAverageArrayTime2, please wait...")
                p_absAverT_Arr = calcAverageArrayTime2(Pabs)
                print(f"At {self._drudeOmegaP=:.3e} --> {p_absAverT_Arr[-1]=:.3e}.")
                self._p_absAverT = p_absAverT_Arr
                
                plt.plot(tIntern1a, p_absAverT_Arr)
                
                plt.title(
                    "Polarization vs time "
                    + f",plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e},wp={self._drudeOmegaP:.1E},wa={self._omegaA},{self._polarField},{self._orient}"
                    #+ f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]",
                    ,fontsize=10,
                )
                plt.grid(True)
                plt.legend(["Px", "Py", "Pz", "|P|", "averT_|P|"])  # legend denotes that what color
                plt.xlabel("t [time]")
                plt.ylabel(r"$P_{x,y,z}$")
                if self._choiseOfRegime in self._accepted_strings:
                    fn = "Polar_" + self._fName
                    filePath = ChangeFileName(fn)
                    plt.savefig(filePath)
                    print(f"Saved: {filePath}")
                plt.show()

            if 1:  #  plot i=dR/dt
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

                print("Calc.calcAverageArrayTime2, please wait...")
                i_absAverT_arr = calcAverageArrayTime2(iabs)
                print(f"At {self._drudeOmegaP=:.3e} --> {i_absAverT_arr[-1]=:.3e}.")
                self._i_absAverT = i_absAverT_arr
                plt.plot(tIntern1a, i_absAverT_arr)

                plt.title(
                    "PhotoCurrent vs time "
                    + f",plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e}, wp={self._drudeOmegaP:.1E}, wa={self._omegaA},{self._polarField},{self._orient}"
                    #+ f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]"
                    ,fontsize=10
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

            if 1: #Plot_3x1                                       
                    Plot_3x1(tIntern1a, N1ListPlt, r"(a) $N_1$", N2ListPlt, r"(b) $N_2$"
                              , tIntern1b, JqpTotalAver_List
                              , r"(c) $\langle J \rangle_T$" # at $\omega_p$" #+f"={self._drudeOmegaP/1e12:.2f}[THz]"
                              , tIntern1a, p_absAverT_Arr,  r"(d) $\langle P \rangle_T$"                              
                              , tIntern1a, i_absAverT_arr,  r"(e) $\langle i_p \rangle_T$"
                              , "t [time] (" + f"{self._numCylsInX}x{self._numCylsInX}"+r" at $\omega_p$"+f"={self._drudeOmegaP/1e12:.3f}[THz])")                    
                    
                    if self._choiseOfRegime in self._accepted_strings:
                        fn = "PopulsAndOther_" + self._fName
                        filePath = ChangeFileName(fn)
                        plt.savefig(filePath)
                        print(f"Saved: {filePath}")
                    plt.show()

            # plot intens and energy  vs t < tAll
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

            # self.CalcElecCurrentInCNT_Old(t2List, self._drudeGammaE, self._FieldEnerTotList) #FieldEzTotList)

            from scipy.ndimage.filters import gaussian_filter1d

            if 1:  # plot Intensity
                IntenSmoothed = gaussian_filter1d(IntensTotList, sigma=2)  # 1.25-0.15)
                # self._IntenSmoothed = IntenSmoothed
                plt.plot(t2List, IntenSmoothed)
                plt.xlabel("t [time]")
                plt.ylabel("Intens_total")  # , N1, N2, N3')
                plt.title(
                    "Intens_av, Intens vs time, "
                    + f",plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e}, wp={self._drudeOmegaP:.1E}, wa={self._omegaA},{self._polarField},{self._orient}"
                    #+ f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]",
                    ,fontsize=10,
                )
                plt.grid(True)
                plt.legend(
                    ["Intens_av(t)", "Intens(t)", "Intens_smth"]
                )  # legend denotes that what color
                if self._choiseOfRegime in self._accepted_strings:
                    fn = "Inten_" + self._fName  # +".png"
                    filePath = ChangeFileName(fn)
                    plt.savefig(filePath)
                    print(f"Saved: {filePath}")
                plt.show()
            #  - - - - - - - - - field in CNT

            if 0:  # plot field in CNT
                fieldInCNT = listFieldInCylsAllTimes[1][1]
                # self._IntenSmoothed = IntenSmoothed
                plt.plot(t2List, fieldInCNT)
                plt.xlabel("t [time]")
                plt.ylabel("Intens_total")  # , N1, N2, N3')
                # plt.title('I_av, I vs time, '+f', lf={self._ampLaserSoc}, wp={self._drudeOmegaP:.1E}, wa={self._omegaA}', fontsize = 12)
                # plt.grid(True)
                # plt.legend(['I_av(t)', 'I(t)', 'I_smth']) # legend denotes that what color
                # if self._choiseOfRegime in self._accepted_strings:
                #     fn = "Inten_" + self._fName #+".png"
                #     filePath = ChangeFileName(fn)
                #     plt.savefig(filePath)
                #     print(f"Saved: {filePath}" )
                plt.show()
            isShowScroll3DBeforeRun = False
            # isShowScroll3DBeforeRun = True
            if isShowScroll3DBeforeRun == True:
                print(f"ShowScroll3DBeforeRun={isShowScroll3DBeforeRun}")
                self.ShowScroll3D(grid, infoGeneral3D, geom)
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
                    f"w_a={omegaA}, plSc={self._regPlaneSoc}, amPlSc={self._ampPlaneSoc:.1e}, wp={self._drudeOmegaP:.1E}",
                    self._choiseOfRegime in self._accepted_strings,
                    self._fName,
                )
            # endregion

            # if 1:
            #     listFieldInCyls = GetFieldInCylsObjects(grid,"Info")
            # self.CalcElecCurrentInCNT_Old(t2List, self._drudeGammaE, listFieldInCyls)

            # - - - - - - - Start FDTD for all socs in the grid
            ColorPrintR("\nDone FDTD simulation.")
            # self.CalcElecCurrentInCNT_Old(t2List, self._drudeGammaE, self._FieldEnerTotList) #FieldEzTotList)

            # grid.run(tFin, progress_bar=False) # already was done as grid.step()

            Ex = grid.E[:, :, :, 0]
            Ey = grid.E[:, :, :, 1]
            Ez = grid.E[:, :, :, 2]
            # Hx = gridLoc.H[:, :, :, 0]; Hy = gridLoc.H[:, :, :, 1]; Hz = gridLoc.H[:, :, :, 2];
            (ipr, L_loc) = CalcIPR1(Ex, Ey, Ez)
            try:
                ColorPrintY(
                    f"\nIPR = {ipr:.3}, L_loc = {L_loc:.3}, omegaP = {self._drudeOmegaP:.3}\n"
                )
            except:
                pass
            print("Visualization:")
            fig, axes = plt.subplots(2, 3, squeeze=False)
        # endregion
        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # ColorPrintY("Run simulation 3D:")
        gridEner = bd.sum(grid.E**2 + grid.H**2, -1)  # field energy
        print(f"Before Run --> gridEner: max={np.max(gridEner):.4g}, min={np.min(gridEner):.4g}")

        #!!grid.run(tFin, progress_bar=True)

        gridEner = bd.sum(grid.E**2 + grid.H**2, -1)
        print(f"After Run --> gridEner: max={np.max(gridEner):.4g}, min={np.min(gridEner):.4g}")
        ##endregion

        if 1:  # Visualization 3D
            ColorPrintG("Visualization 3D:")
            # fig, axes = plt.subplots(2, 3, squeeze=False)
            titles = ["Ex: xy", "Ey: xy", "Ez: xy", "Hx: xy", "Hy: xy", "Hz: xy"]

            zBgn = self._zBgn if Nz > self._zBgn else int(self._zBgn / 2)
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
            # region plot  fields 3x2
            if 1:  #
                import matplotlib.pyplot as plt1

                fig, axes1 = plt1.subplots(2, 3, squeeze=False)
                m = max(abs(fields.min().item()), abs(fields.max().item()))
                fieldZ = []
                ii = 0
                for ax, field, title in zip(axes1.ravel(), fields, titles):
                    ax.set_axis_off()
                    ax.set_title(title)
                    # ax.imshow(bd.numpy(field), vmin=-m, vmax=m, cmap="RdBu")
                    fildPlot = field
                    if ii == 3:
                        fieldZ = bd.numpy(fildPlot)
                    ii += 1
                    # fildPlot=np.log(np.abs(field))
                    ax.imshow(bd.numpy(fildPlot), vmin=-m, vmax=m, cmap="hsv")
                # plt1.show()
            else:
                # h, w = 10, 10        # for raster image
                nrows, ncols = 5 - 3, 4 - 1  # array of sub-plots
                # figsize = [6, 8]     # figure size, inches
                figsize = [5 + 2 - 0.75, 7 - 2.9]  # figure size, inches

                # prep (x,y) for extra plotting on selected sub-plots
                # xs = np.linspace(0, 2*np.pi, 60)  # from 0 to 2pi
                # ys = np.abs(np.sin(xs))           # absolute of sine

                # create figure (fig), and array of axes (ax)
                fig, ax = plt.subplots(nrows=nrows, ncols=ncols, figsize=figsize)
                plt.tight_layout()
                # plot simple raster image on each sub-plot
                for i, axi in enumerate(ax.flat):
                    # i runs from 0 to (nrows*ncols-1)
                    # axi is equivalent with ax[rowid][colid]
                    # img = np.random.randint(10, size=(h,w))
                    img = fields[i]
                    axi.imshow(img, alpha=0.15, cmap="hot")
                    # get indices of row/column
                    rowid = i // ncols
                    colid = i % ncols
                    # write row/col indices as axes' title for identification
                    # axi.set_title("Row:"+str(rowid)+", Col:"+str(colid))
                    axi.set_title(titles[i])
                # plt.tight_layout()
                # plt.show()
            # endregion

        if 1:  # Scroll 3D
            self.ShowScroll3D(grid, infoGeneral3D, geom)

        ColorPrintY("Visualize the optical energy inside the grid:")
        plt.figure()
        plt.title(
            infoGeneral3D
            #+ f", plSc={self._regPlaneSoc}, amPlSc={self._ampPlaneSoc:.1e}, $\omega_p$={self._drudeOmegaP:.1E},{self._polarField},{self._orient}",
            + f", plSc={self._regPlaneSoc}, amPlSc={self._ampPlaneSoc:.1e}, w_p={self._drudeOmegaP:.1E},{self._polarField},{self._orient}"
            #+ f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]",
            ,fontsize=10,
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
        plt.show()

        # self.ShowStiched_inverse_permittivity( grid, 'En.'+infoGeneral3D+f', planeSoc={self._numPlaneSocs},$\omega_p$={self._drudeOmegaP:.1E}')
        self.ShowStiched_permittivity(
            grid,
            "En.perm."
            + infoGeneral3D
            #+ f",gm{geom},$\omega_p$={self._drudeOmegaP:.1E}",
            + f",gm{geom},w_p={self._drudeOmegaP:.1E}",
        )

        if isShowVisual == True:
                grid.save_data()  # saving detector readings   
                print("grid.save_data() --> Done3") 
                df = np.load(os.path.join(simfolder, "detector_readings.npz"))
                print("np.load(os.path.join(simfolder... --> Done3")

                print("fdtd.dB_map_2D(df --> Start3") 
                #fdtd.dB_map_2D(df["detector (E)"])
                import warnings; warnings.filterwarnings("ignore") # TODO: fix plot_detection to prevent warnings
                dB_map_2D_1(df["detector (E)"], ttl=infoGeneral3D+f", w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}"
                            +f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]"
                            +f"zBgn={self._zBgn}")
                print("fdtd.dB_map_2D(df --> Done3") 

                print("plt Show wait --> wait3...") 
                plt.show() 
                print("show fdtd.dB_map_2D(df --> Done3")

        print("\n--->\n" + self.ToString() + "<---\n")
        print("\n- Done. Time %.3s sec. ---" % (time.time() - start_time))
        if self._isSaveMLab == True:
            self.SaveToMLab(infoFName=self._fNameClass + "FromClass")
        ColorPrintM("\n\tFinish -3D.\n- - - - - - - - - - - - - - - -\n")

    # - end MainClassCalcFDTD - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    # ==========================================self Methods ==============================

    def ShowScroll3D(self, grid, infoGeneral3D, geom):
        # https://www.geeksforgeeks.org/3d-scatter-plotting-in-python-using-matplotlib/
        gridEner = bd.sum(grid.E**2 + grid.H**2, -1)  # grid.grid_energy
        # randRegime = self._randRegim
        # EE = grid.E[:, :, :, 0] #Ez-x
        EE = gridEner[:, :, :]
        mm = self._pmlBgn * self._mmValue
        # mm=0 #!!
        nn = grid.Nx  # extract comp domain
        nnZ = grid.Nz  # extract comp domain
        EE1 = EE[0 + mm : nn - mm, 0 + mm : nn - mm, 0 + mm : nnZ - mm]
        self._EE1 = EE1
        # if (self._isSaveMLab3D == True):
        # if self._choiseOfRegime == "Save plots 2D y 3D png":

        # doSavePlot = self._choiseOfRegime in self._accepted_strings
        # if doSavePlot == True:
        #     # EE1 = np.log(np.abs(EE1)+1e-19) #OK
        #     EE1 = np.log(np.abs(EE1)+1e-9) #debug
        #     z = self._fieldInCenter = EE1[:, :, int(grid.Nx/2)]
        #     plt.imshow(z, interpolation='spline36', cmap="Accent")
        #     plt.show()

        #     if self._choiseOfRegime == "Save plots 2D y 3D png":
        #         SaveArr3D(EE1, f'_N{self._NSoc}g{self._Nz}_'+self._fNameClass)

        # EE1 = np.log(np.abs(EE1)+1e-19) #OK
        EE1 = np.log(np.abs(EE1) + 1e-9)  # debug
        self._fieldInCenter = EE1[:, :, int(grid.Nz / 2) - 1]
        # EE1 = -(np.abs(EE1)) #debug
        # mm=self._pmlBgn; nn=grid.Nx
        # EE = EE[0+mm:nn-mm, 0+mm:nn-mm, 0+mm:nn-mm]
        ScrollArray3D(
            EE1,
            "En."
            + infoGeneral3D
            + f",plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc:.1e},w_p={self._drudeOmegaP:.1E}",
            savePlot=True,
            fName="Center_" + self._fName,
        )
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
# - PlotPermittivityInPlane - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    def PlotPermittivityInPlane(self):
        ColorPrintM("Entering PlotPermittivityInPlane...")

        #DisplayArrCylinder(self._diamExt, int(self._hCyl), self._numCylsInX, self._sizeBgn, color0 = 'Blue')
        DisplayArrCylinder(self._diamExt, int(self._hCyl), self._numCylsInX, self._sizeBgn)

        LengthScale = self._LengthScale

        lenObj = self._diamExt
        indRefr = self._indRefr

        sizeXYBgn = self._sizeBgn
        Nsize = int(sizeXYBgn)  # 100

        Nz = self._sizeNz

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
        (gridLoc, infoGeneral3D) = self.CreateWalledCylinders(
                gridLoc, lenObj, indRefr, info, isDrude=True)

        self.ShowStiched_permittivity(gridLoc, info)
#--------------------
        if False: #deb show cluster errors!
            NSoc = self._NSoc
            
            periodSoc = (
                self._wlengthSoc * self._LengthScale / SPEED_LIGHT
            )

            [gridLoc, NSoc] = self.CreateStructAndSocs(
                gridLoc, NSoc, indRefr, periodSoc)

            socsInGrid=0
            coordinates = []  # show cluster of socs
            nSocs = len(gridLoc.sources)
            for i in range(nSocs):
                # if type(grid.sources[i]) is fdtd.sources.PointSource:
                if isPointSource(gridLoc, i):
                    socsInGrid += 1
                    coordinates.append(
                        [gridLoc.sources[i].x, gridLoc.sources[i].y, gridLoc.sources[i].z]
                    )

            if 0:
                xClustPlot, yClustPlot, zClustPlot = CalcTspSoc_all(gridLoc.sources, gridLoc.sources)


            Cluster3D(
                coordinates,
                23 + 1, #OK, eps
                #0.5,
                #45,
                #1e-9,
                #f"plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc},$\omega_p$={self._drudeOmegaP:.1E}",
                #f"plSc={self._regPlaneSoc},amPlSc={self._ampPlaneSoc},w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}",
                f"{socsInGrid=}, w_p={self._drudeOmegaP:.1E},{self.strGeomSocInfoArr}" ,
                None, None, None
            )  # int(grid.Nx/4)) #23+1)

#--------------             
        return
    # - SimpleCalcJqp - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    def SimpleCalcJqp(self, omegaP=0.0, isShowPermitt=False):
       
        whatCalc = self.whatCalc
        ColorPrintM(f"Entering SimpleCalcJqp for {whatCalc=}...")
        LengthScale = self._LengthScale
        SPEED_LIGHT: float = 299_792_458.0  # [m/s] speed of light
        periodTime = LengthScale / SPEED_LIGHT
        tFin = self._tFin
        lenObj = self._diamExt
        indRefr = self._indRefr

        sizeXYBgn = self._sizeBgn
        Nsize = int(sizeXYBgn)  # 100

        Nz = self._sizeNz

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

        # listIPR = [];
        listJQP = []
        listJQP_aver = []
        listOmegaP = []
        diffsAllWpCorrs2 = []
        # omegas = [1.0e13, 1.0e12, 1.0e11, 1.0e10, 1.0e9, 1.0e8, 1.0e7, 1.0e6, 1.0e5, 1.0e4, 1.0e3]
        # omegas = [2.0e15, 2.0e12, 2.0e10, 2.0e8, 2.0e7]
        # omegas = np.array([2e15, 2e+13, 2e12, 1e+11, 2e10, 5e+09, 2e+09, 5e+08, 2e8,1e8,.5e8,2e7,4e6,3e6,2e6,1e6,2e4,2e2])
        
        # omegas = [2.0e10, 2.0e8, 2.0e7]
        # omegas = [2e13]
        if 1:
            ColorPrintY(f"Use omega_p={omegaP:0.1E}")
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
            self._drudeOmegaP = omegaP
            listOmegaP.append(omegaP)
            lenObj = self._diamExt  # 10 + 5 #!!debug
            # ii0=7; ii1=ii0+lenObj; iStep=15
            # jj0=7; jj1=jj0+lenObj; jStep=15
            info = "info"
            (gridLoc, infoGeneral3D) = self.CreateWalledCylinders(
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
            else: #NSoc != 2

                if self._usePeriodicSocs == True:                    
                    periodSoc = self._wlengthSoc * self._LengthScale / SPEED_LIGHT
                    (grid, NSocsOutCyls, arrNodesX, arrNodesY) = InsertPeriodicSocsInGrid(grid = grid, isShowSocs=False
                                , periodSoc=periodSoc,spaceStep = grid.grid_spacing, numCylsInX=self._numCylsInX                                 
                                , numCylsInY=self._numCylsInY, disp=int(self._iStepC), gamMC=0.91)
                # (gridLoc, NSoc, NSocsOutCyls) = GenerateRandomSocs3D(
                #     NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                # )
                if self._useRandSocs == True:
                    (grid, NSoc, NSocsOutCyls) = GenerateRandomSocs3D(
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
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
                       displCassini=0

                    #displCassini = self._displCassini
                    [grid, NSoc, NSocsOutCyls] = GenerateCicleSocs3D( #circ socs
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT \
                            , disp=50+displCassini, rXY=self.GeomSocsPar, regimSocs="Cassini", a0=a0, isSocsOnlyOut_CNT = self.isSocsOnlyOut_CNT
                    )

            socs = len(gridLoc.sources)
            if socs>3:
                ColorPrintC(f"\t\tAt t=0 the number of sources={len(gridLoc.sources)}") #, tOff={tOff}.")
            else:
                ColorPrintR>(f"\t\tAt t=0 the number of sources={len(gridLoc.sources)}<=3") #, tOff={tOff}.")
            #print(f"At t=0 the number of random sources={len(gridLoc.sources)}.")
            NSoc = NSocsOutCyls
            self._NSocsOutCyls = NSocsOutCyls

            if self._drudeOmegaP == 0.0:
                print(f"Initialized NSocsOutCyls={self._NSocsOutCyls}")
                return

            # print(gridLoc)
            equation4lvl = Equation4lvl(yParams)  # calc.population N0...N3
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
            # tAll = range(1, tFin)  # 0, 1, 2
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
                    f"grid.step()--> time_steps_passed={gridLoc.time_steps_passed}, t0=tInit={t0}--> tFin=t={t}, wP={self._drudeOmegaP:.3e}    ",
                    end="\r",
                )
                # print(f'tFin=t={t}, t0=tInit={t0}')

                tFin_list.append(t - 0)
                if len(tFin_list) > 3 - 2 + 0:
                    tFin_list.remove(tFin_list[0])

                    # printListOfSocs(grid, f't={t}')

                    yInit = []
                    for j in range(0, NSoc): # for all the socs!
                        xx, yy, zz = (
                            gridLoc.sources[j].x,
                            gridLoc.sources[j].y,
                            gridLoc.sources[j].z,
                        )  # get j-source [there are exactly nSocs sources!]
                        vectorField = gridLoc.E[
                            xx, yy, zz
                        ]  # get field value in the position of j-source position

                        if (
                            np.isnan(vectorField[0]) == True
                            or np.isnan(vectorField[0]) == True
                            or np.isnan(vectorField[0]) == True
                        ):
                            ColorPrintR(f"t={t}, vectorField[0]={vectorField[0]}")
                            vectorField = [0.0, 0.0, 0.0]
                            ColorPrintY(str(vectorField[0]))
                        # solution eq. for P,i,N vs tIntern at fixed E:
                        # print(f'Init ODE: t0={t0},tFin={tFin},yInit[14]={yInit[14]:.4},yInit[15]={yInit[15]:.4}')

                        # - ODE --->>
                        yInit[:] = yInitArray[:, j]
                        result_odeint = equation4lvl.MainEquation4lvl(
                            vectorE=vectorField,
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
                        if 0:  # without field, debug
                            amp = self._ampLaserSoc * t
                            socCurrentPowerList.append(amp)  # debug
                        else:
                            ampTmp = self._ampLaserSoc
                            ampSocVect[0] = ampTmp * (i_aX[-1] + i_bX[-1]) * cosRand
                            # x-component  (dPax/dt+dPbx/dt)
                            ampSocVect[1] = ampTmp * (i_aY[-1] + i_bY[-1]) * cosRand
                            # y-component  (dPay/dt+dPby/dt)
                            ampSocVect[2] = ampTmp * (i_aZ[-1] + i_bZ[-1]) * cosRand
                            # z-component  (dPaz/dt+dPbz/dt)
                            ampRes = np.abs(
                                #ampSocVect[0]
                                ampSocVect[2] #!! z comp
                            )  # right part of M.Eq. = (dPax/dt+dPbx/dt)
                            socCurrentPowerList.append(
                                ampRes
                            )  # add socs for given j and t
                        tIntern1 = np.arange(0, tFin, tStepODE)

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
                    # - - - - - - end loop for j all socs --------------------------------------------------------------------
                    #factor = 1e-0
                    # printListOfSocs(gridLoc, f'Partial final, t={t}')
                    # printListOfSocs(gridLoc, f'Before modify Partial final, t={t}')
                    self.ModifyAmplOfSocs(
                        gridLoc,
                        periodSoc,
                        #factor=factor,
                        socCurrentPowerList=socCurrentPowerList,
                        freq=freqSoc0,
                    )
                    # printListOfSocs(gridLoc, f'After modify Partial final, t={t}')
                    tInit = t
            # - - - end loop for i,t ---------------------------------------------
            self._t2 = t2List = np.arange(0, tFin, 1)
            # tmp=1
            # fNameFields = self._fName+'_FieldInts.csv'
            # SaveLists_to_columnsCSV3(fNameFields,t2List, IntensTotList, IntensAverTotList)
            # self._t2, self._IntensTotList, self._IntensAverTotList = t2List, IntensTotList, IntensAverTotList

            ColorPrintR("\nDone FDTD simulations.")
            # gridLoc.run(tFin, progress_bar = self._showProgress)

            Ex = gridLoc.E[:, :, :, 0]
            Ey = gridLoc.E[:, :, :, 1]
            Ez = gridLoc.E[:, :, :, 2]
            self._ex = Ex
            self._ez = Ez
            self._gridEnerTotal = bd.sum(
                gridLoc.E**2 + gridLoc.H**2, -1
            )  # density of grid.grid_energy   for time = t
            # shpE=np.shape(self._gridEnerTotal)
            # gridEnerTotal2D=np.zeros((shpE[0],shpE[1]))
            # gridEnerTotal2D = self._gridEnerTotal[:,:,0]
            # Plot3D_1(gridEnerTotal2D)
            # Hx = gridLoc.H[:, :, :, 0]; Hy = gridLoc.H[:, :, :, 1]; Hz = gridLoc.H[:, :, :, 2];
            # (ipr, L_loc) = CalcIPR1(Ex, Ey, Ez )
            
            # - - - - - - - - - - - - - - - - - - -

        #region emitters correlations
            #isShowCorrel = True
            #isShowCorrel = False
            self._NSocsOutCyls = NSocsOutCyls
            #isShowCorrel = self.whatCalc == "Corr vs Wp"
            isShowCorrel = "Corr vs Wp" in self.whatCalc  
            isShowCorrelPlot = "Corr vs Wp plot" in self.whatCalc   
            if isShowCorrel == True: #calc and corel of emitters
                tIntern1 = np.arange(0, tFin, tStepODE)
                tIntern1a, allPhCurr, _ = CalcPhotCurrForAllSocsSimple2(NSocsOutCyls, i_aXSum_list, i_aYSum_list, i_aZSum_list, tAll, tIntern1)
                referWp = 2.3e12
                shp = np.shape(allPhCurr)
                print(f"{shp=}")
                i_Ph_x1 = allPhCurr[0][:]                
                shp1 = np.shape(i_Ph_x1)
                print(f"{shp1=}")
                
                ColorPrintY(f"{NSocsOutCyls=}, {len(tIntern1a)=}, {len(i_Ph_x1)=}") #, {1+lines*line=}")

                if NSocsOutCyls<4:
                    ColorPrintR(f"Error: {NSocsOutCyls=}<4")
                    tmpp1=0                     
                     
                i_Ph_x = np.zeros((4,shp1[0]))
                i_Ph_y = np.zeros((4,shp1[0]))
                i_Ph_z = np.zeros((4,shp1[0]))
                i_abs0 = np.zeros((4,shp1[0]))

                # 0+0-x, 1+0-y, 2+0-z 0-st emitter x,y,z components
                i_Ph_z[0,:] = allPhCurr[2+0][:] #z -component
                i_Ph_z[1,:] = allPhCurr[2+3][:] 
                i_Ph_z[2,:] = allPhCurr[2+6][:] 
                i_Ph_z[3,:] = allPhCurr[2+9][:] 

                i_Ph_x[0,:] = allPhCurr[0+0][:] #z -component
                i_Ph_x[1,:] = allPhCurr[0+3][:] 
                i_Ph_x[2,:] = allPhCurr[0+6][:] 
                i_Ph_x[3,:] = allPhCurr[0+9][:] 

                i_Ph_y[0,:] = allPhCurr[1+0][:] #z -component
                i_Ph_y[1,:] = allPhCurr[1+3][:] 
                i_Ph_y[2,:] = allPhCurr[1+6][:] 
                i_Ph_y[3,:] = allPhCurr[1+9][:] 

                for i in range(4):
                        i_abs0[i,:] = np.sqrt(i_Ph_x[0+i*1][:]**2+i_Ph_y[0+i*1][:]**2+i_Ph_z[0+i*1][:]**2)

                #isShowCorrelPlot = self.isShowCorrelPlot
                #if 1:
                fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6+4,4+2))
                if isShowCorrelPlot == True:
                    # fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6+4,4+2))
                    fontSz=11
                    #fig.suptitle(r'Case 3D, $\omega_p$' + f"={omegaP:.2e}: "+r"$i_{ph}(t)$ and emitter correlations:", fontsize=fontSz)
                    thisTitle = \
                        f"Case {self._dim}D,Soc={self._NSoc}_{self._NSocsOutCyls},Nz={self._Nz},geom={self.GeomSocsName[:4]},hCyl={self._hCyl},pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]"
                        
                    fig.suptitle(thisTitle +r", $i_{ph}(t)$ and emitter correlations:", fontsize=fontSz)
                    
                    
                    ax1.plot(tIntern1a, i_Ph_z[0,:],'-', label="i_Ph_z0") # 0-emitter, y)   
                    ax1.plot(tIntern1a, i_Ph_z[1,:],'-', label="i_Ph_z1")
                    ax1.plot(tIntern1a, i_Ph_z[2,:],'-', label="i_Ph_z2")
                    ax1.plot(tIntern1a, i_Ph_z[3,:],'-', label="i_Ph_z3") # 3-emitter

                    ax1.plot(tIntern1a, i_Ph_x[0,:],'-.', label="i_Ph_x0") # 0-emitter, y)   
                    ax1.plot(tIntern1a, i_Ph_x[1,:],'-.', label="i_Ph_x1")
                    ax1.plot(tIntern1a, i_Ph_x[2,:],'-.', label="i_Ph_x2")
                    ax1.plot(tIntern1a, i_Ph_x[3,:],'-.', label="i_Ph_x3") # 3-emitter  

                    ax1.plot(tIntern1a, i_Ph_y[0,:],'--', label="i_Ph_y0") # 0-emitter, y)   
                    ax1.plot(tIntern1a, i_Ph_y[1,:],'--', label="i_Ph_y1")
                    ax1.plot(tIntern1a, i_Ph_y[2,:],'--', label="i_Ph_y2")
                    ax1.plot(tIntern1a, i_Ph_y[3,:],'--', label="i_Ph_y3") # 3-emitter  


                    #ax1.title(f"{omegaP=:.2e}")
                    ax1.legend()
                    ax1.set_xlabel("t"); ax1.set_ylabel("i_Ph_z 0..3"); ax1.grid(True)
                    ax1.set_title(f"(a) $\omega_p$={omegaP:.2e}", fontsize=fontSz)
                
                corrXY = np.zeros((4,4,2*len(tIntern1a)-1))
                for i in range(0,4):
                        for j in range(i+1,4):
                                
                             # calc correl:
                            if 0: # calc correl of i_absAverT of emitters   
                                sigY = i_abs0[j,:] #debug
                                sigX = i_abs0[i,:] #debug
                                # sigY = i_Ph_x[j,:] #debug
                                # sigX = i_Ph_x[i,:] #debug
                                self.infoCorr = "_3d |i|"
                            else:                                
                                sigY = i_Ph_z[j,:]
                                sigX = i_Ph_z[i,:] 
                                self.infoCorr = "_3d i_z"

                            if 0: # old calc                                                                       
                                    #sigX = sigX/np.max(sigX); sigY = sigY/np.max(sigY);     
                                sigX -= np.mean(sigX); sigY -= np.mean(sigY)   

                                    #corrXY0 = signal.correlate(sigY, sigX, mode='full')
                                corrXY[i,j,:] = signal.correlate(sigY, sigX, mode='full')[:]                                    
                            else: # new from SEM_EDOF
                                corrXY[i,j,:] = CalcCcorSEM_EDOF(sigX,sigY)[:]
                            
                            lags = signal.correlation_lags(len(sigX), len(sigY))
                            #isNormalCorr = True #normalize
                            isNormalCorr = False
                            if isNormalCorr == True:
                                corrXY[i,j] = np.array(corrXY[i,j])
                                corrXY[i,j] /= np.max(corrXY[i,j])
                                                # corrXX /= np.max(corrXX)
                                                # corrYY /= np.max(corrYY)
                    # plot corrXY for 0 and 1 emitters - - - - - - - - - -
                        
                        if isShowCorrelPlot == True:
                            ax2.set_xlabel("lags"); ax2.set_ylabel(f"$corr(i_p$_{i},{j})"+f'{self.infoCorr}'); ax2.grid(True)
                            ax2.set_title(f"(b) socsOut={NSocsOutCyls}, {len(sigX)=})", fontsize=fontSz)
                            ax2.plot(lags, corrXY[i,j],label=f"{i},{j}")
                            ax2.legend()                            
                            plt.tight_layout()
                            #plt.show()
                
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
            #endregion emitters correlations  
                           
# - - - - - - - - - - - - - - - - - - -            
            [JqpTotal, JqpTotalAver] = Calc_JqpTotalAverH_vs_TimeSimple(
                gridLoc, JqpTotal_List, JqpTotalAver_List, t
            )  # change JqpTotal_List, JqpTotalAver_List
            
            ColorPrintY(f"\n {JqpTotal=:.3}, {JqpTotalAver=:.3}, {omegaP=:.3}\n")            

            listJQP.append(JqpTotal)
            listJQP_aver.append(JqpTotalAver)
            
            ColorPrintM("Delete gridLoc, equation4lvl:")
            del gridLoc
            del equation4lvl

            import gc

            # Returns the number of objects it has collected and deallocated
            collected = gc.collect()
            # Prints Garbage collector as 0 object
            print("Garbage collector: collected", "%d objects." % collected)
            ColorPrintM("Deleted.")
        # - - - -  end if omegaP
        
        return [JqpTotal, JqpTotalAver, diffsAllWpCorrs2]
    # - -end SimpleCalcJqp- - - -
    # - SimpleCalcIPR_ElCurr - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    """ hasCalcIPR = True;
        hasCalcElCurrentCNT = not hasCalcIPR
    """
    # - SimpleCalcIPR - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    def SimpleCalcIPROld(self, omegaP):
        ColorPrintM("Entering SimpleCalcIPROld...")
        LengthScale = self._LengthScale
        SPEED_LIGHT: float = 299_792_458.0  # [m/s] speed of light
        periodTime = LengthScale / SPEED_LIGHT
        tFin = self._tFin
        lenObj = self._diamExt
        indRefr = self._indRefr
        tOff = self._tOff

        sizeXYBgn = self._sizeBgn
        Nsize = int(sizeXYBgn)  # 100
        Nz = int(self._sizeNz)  # 100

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

        listIPR = []
        listOmegaP = []
        # omegas = [1.0e13, 1.0e12, 1.0e11, 1.0e10, 1.0e9, 1.0e8, 1.0e7, 1.0e6, 1.0e5, 1.0e4, 1.0e3]
        # omegas = [2.0e15, 2.0e12, 2.0e10, 2.0e8, 2.0e7]
        # omegas = np.array([2e15, 2e+13, 2e12, 1e+11, 2e10, 5e+09, 2e+09, 5e+08, 2e8,1e8,.5e8,2e7,4e6,3e6,2e6,1e6,2e4,2e2])
        omegas = np.array(
            [
                2.0e02,
                2.0e04,
                1.0e06,
                2.0e06,
                3.0e06,
                4.0e06,
                2.0e07,
                5.0e07,
                1.0e08,
                2.0e08,
                5.0e08,
                2.0e09,
                5.0e09,
                2.0e10,
                1.0e11,
                2.0e12,
                2.0e13,
                2.0e15,
            ]
        )
        # omegas = [2.0e10, 2.0e8, 2.0e7]
        # omegas = [2e13]
        if 1:
            ColorPrintY(f"Use omega_p={omegaP:0.1E}")
            gridLoc = fdtd.Grid(
                (Nsize, Nsize, Nz),
                # grid_spacing=0.05 * WAVELENGTH,
                grid_spacing=0.1 * LengthScale,
                permittivity=1.0,
                permeability=1.0,
            )  # gridLoc
            print("\n- - - - - - - - - -")
            print(gridLoc)
            print("- - - - - - - - - -\n")
            # boundaries
            pmlWidth = self._pmlBgn
            gridLoc = CreatePML3D(gridLoc, pmlWidth)

            self._drudeOmegaP = omegaP
            listOmegaP.append(omegaP)
            lenObj = self._diamExt  # 10 + 5 #!!debug
            # ii0=7; ii1=ii0+lenObj; iStep=15
            # jj0=7; jj1=jj0+lenObj; jStep=15
            (gridLoc, infoGeneral3D) = self.CreateWalledCylinders(
                gridLoc, lenObj, indRefr, "info", isDrude=True
            )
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
                (gridLoc, NSoc, NSocsOutCyls) = GenerateRandomSocs3D(
                    NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                )
            print(f"At t=0 the number of random sources={len(gridLoc.sources)}.")
            NSoc = NSocsOutCyls
            self._NSocsOutCyls = NSocsOutCyls

            # print(gridLoc)
            equation4lvl = Equation4lvl(yParams)  # calc.population N0...N3
            # print(equation4lvl.ToString())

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
            # tAll = range(1, tFin)  # 0, 1, 2
            tAll = range(1, tFin + 0)
            tInit = 0
            IntensAverTotList = []
            # IntensAverXArray=[]; IntensAverYArray=[]; IntensAverZArray=[];
            IntensTotList = []
            # socCurrentPowerList = []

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
            photoCurr_aXSum_list = []
            i_aYSum_list = []
            i_aZSum_list = []

            tFin_list = [0]
            soc0 = gridLoc.sources[0]
            periodSoc = soc0.period
            freqSoc0 = soc0.frequency
            # print(gridLoc.sources)



            for i, t in enumerate(tAll):

                # check to see if the cancel button was clicked and exit loop if clicked

            # done with loop... need to destroy the window as it's still open


                gridLoc.step()  # !-->> that is grid.update_E();  grid.update_H(); grid.time_steps_passed += 1

                # socCurrentPowerList.clear()
                socCurrentPowerList = []
                t0 = tInit
                tFin = t
                tStepODE = 0.01
                print(
                    f"grid.step()--> time_steps_passed={gridLoc.time_steps_passed}, t0=tInit={t0}--> tFin=t={t}, wP={self._drudeOmegaP:.3e}    ",
                    end="\r",
                )
                # print(f'tFn=t={t}, t0=tInit={t0}')

                tFin_list.append(t - 0)
                if len(tFin_list) > 3 - 2 + 0:
                    tFin_list.remove(tFin_list[0])
                # printListOfSocs(grid, f't={t}')
                if 1:
                    tIntern1 = self.CalcFieldInSocPos(
                        gridLoc,
                        NSoc,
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
                        i_aYSum_list,
                        i_aZSum_list,
                        socCurrentPowerList,
                        tOff,
                        t0,
                        tFin,
                    )

                    #factor = 1e-0
                    # printListOfSocs(gridLoc, f'Partial final, t={t}')
                    # printListOfSocs(gridLoc, f'Before modify Partial final, t={t}')
                    self.ModifyAmplOfSocs(
                        gridLoc,
                        periodSoc,
                        #factor=factor,
                        socCurrentPowerList=socCurrentPowerList,
                        freq=freqSoc0,
                    )
                    # printListOfSocs(gridLoc, f'After modify Partial final, t={t}')
                    tInit = t
            # - - - end loop for i,t

            self._t2 = t2List = np.arange(0, tFin, 1)
            # tmp=1
            # fNameFields = self._fName+'_FieldInts.csv'
            # SaveLists_to_columnsCSV3(fNameFields,t2List, IntensTotList, IntensAverTotList)
            # self._t2, self._IntensTotList, self._IntensAverTotList = t2List, IntensTotList, IntensAverTotList

            ColorPrintR("\nDone FDTD simulations.")
            # gridLoc.run(tFin, progress_bar = self._showProgress)

            Ex = gridLoc.E[:, :, :, 0]
            Ey = gridLoc.E[:, :, :, 1]
            Ez = gridLoc.E[:, :, :, 2]
            self._ex = Ex
            self._ez = Ez
            self._gridEnerTotal = bd.sum(
                gridLoc.E**2 + gridLoc.H**2, -1
            )  # density of grid.grid_energy   for time = t
            # Hx = gridLoc.H[:, :, :, 0]; Hy = gridLoc.H[:, :, :, 1]; Hz = gridLoc.H[:, :, :, 2];
            (ipr, L_loc) = CalcIPR1(Ex, Ey, Ez)
            # (ipr,L_loc) = CalcIPR1(gridLoc.E[:,:,:,0], gridLoc.E[:,:,:,1], gridLoc.E[:,:,:,2])

            listIPR.append(ipr)
            ColorPrintY(f"\nIPR = {ipr:.3}, L_loc = {L_loc:.3}, omegaP = {omegaP:.3}\n")
            # using dictionary comprehension
            # to convert lists to dictionary
            # listIPR = []; listOmegaP
            ColorPrintM("Delete gridLoc, equation4lvl:")
            del gridLoc
            del equation4lvl

            import gc

            # Returns the number of objects it has collected and deallocated
            collected = gc.collect()
            # Prints Garbage collector as 0 object
            print("Garbage collector: collected", "%d objects." % collected)
            ColorPrintM("Deleted.")
        # - - - -  end if omegaP
        return (ipr, L_loc)
    # - SimpleCalcElCurrentCNT - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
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
        # print(f'Entering ModifyAmplOfSocs {len(grid.sources)=}')
        thisDeb = False
        #thisDeb = True
        if 1:
            nn = len(grid.sources)
            for j2 in range(0, nn):
                if type(grid.sources[j2])==fdtd.PlaneSource:
                    mutchesPlaneSocsList = mutchesSocList(grid.sources, fdtd.PlaneSource)
                    if thisDeb == True: print(f'\n Before del. *** numPlaneSocs={len(mutchesPlaneSocsList)}')
                    grid.sources.pop(j2)
                    mutchesPlaneSocsList = mutchesSocList(grid.sources, fdtd.PlaneSource)
                    if thisDeb == True: print(f' After del. *** numPlaneSocs={len(mutchesPlaneSocsList)}')
                    #nn = nn-1
                    break

        # if 1:
        #     print(f'\n{len(howMuchSoucers(grid.sources, fdtd.PlaneSource))=}')
        #     print(f'{len(howMuchSoucers(grid.sources, fdtd.PointSource))=}')

        if thisDeb == True:
            mutchesPlaneSocsList = mutchesSocList(grid.sources, fdtd.PlaneSource)
            mutchesPointSocsList = mutchesSocList(grid.sources, fdtd.PointSource)
            print(f'\n--numPlaneSocs={len(mutchesPlaneSocsList)}')
            print(f'--numPointSocs={len(mutchesPointSocsList)}')

        grid.sources = removePlaneSocsFromList(grid.sources, fdtd.PlaneSource) # remove plane Soc to avoid lasing
        if thisDeb == True:
            mutchesPlaneSocsList = mutchesSocList(grid.sources, fdtd.PlaneSource)
            mutchesPointSocsList = mutchesSocList(grid.sources, fdtd.PointSource)
            print(f'\n-->> numPlaneSocs={len(mutchesPlaneSocsList)}')
            print(f'-->> numPointSocs={len(mutchesPointSocsList)}')

        nSocs0 = len(grid.sources)
        # soc0= grid.sources[0]
        # period = soc0.period
        # periodTime = period
        # j1 = 0
        # zz = 0


        for j2 in range(0, nSocs0):
            if 1:  # (grid.sources[j1] < grid.Nz):
                xx, yy, zz = grid.sources[j2].x, grid.sources[j2].y, grid.sources[j2].z
                # if zz <= self._shftSun10:  # no modify sun socs
                #     continue
                if (type(grid.sources[j2]) == fdtd.PointSource):
                #if 1:  # (j1<len(socCurrentPowerList)):
                    newSource = fdtd.PointSource( #create new source
                        period=periodTime, amplitude=socCurrentPowerList[j2] #* factor
                    )
                if (type(grid.sources[j2]) == fdtd.PlaneSource):
                    newSource = fdtd.PlaneSource( #create new source
                        period=periodTime, amplitude=socCurrentPowerList[j2] #* factor
                    )

                newSource.frequency = freq
                grid[
                    xx, yy, zz
                    ] = newSource  # insert new point source (with new parameters) in the same place (in tail of list)
                # j1 = j1 + 1
            ###printListOfSocs(grid, 'After change')
        # - - - - - - - for j1
        # for j1 in range(0, nSocs): # remove old (no-updated) sources which are in the begin after inserting new sources
        #     grid.sources.pop(0)
        for ii in range(
            0, self._NSocsOutCyls - 0
        ):  # remove old (no-updated) sources which are in the begin after inserting new sources
            # if zz <= self._shftSun10:  # no modify sun socs
            #     continue
            #if type(grid.sources[ii]) is : #plane?
            #if type(grid.sources[ii]) is fdtd.sources.PointSource:
            grid.sources.pop(0) #OK
            # print(f'delete {grid.sources[self._numbSuns].name=}')
            # grid.sources.pop(self._numbSuns)
        # printListOfSocs(grid, 'Final')
        if nSocs0 != len(grid.sources):

            # matches = matchesInSources(grid.sources, "planeSoc")
            # print(f"{matches=}")

            print(
                f"\n\tError at leaving ModifyAmplOfSocs {nSocs0=} != {len(grid.sources)=}"
            )

        N = self._sizeBgn

        ampPlaneSoc = self._ampPlaneSoc
        if thisDeb == True:
            print(f'Before ins. numPlaneSocs={len(mutchesSocList(grid.sources, fdtd.PlaneSource))}')
            print(f'numPointSocs={len(mutchesSocList(grid.sources, fdtd.PointSource))}')

        # case soc. radiates from x with polariz 'y'
        regPlaneSoc = self._regPlaneSoc
        if regPlaneSoc > 0: # add plane soc
        #if 0: # avoid to add plane soc
            nPml = self._pmlBgn
            if self._regPlaneSoc == 1: # does not depends on y,z
                #xPlaneMin, xPlaneMax = 10+N//10, 10+N//10
                xPlaneMin, xPlaneMax = nPml+1, nPml+1 
                #OK, initially the front (|| to y and ||  of z) is localized in the top of x and this front and latter front propagates (k vector ||) along of x
                # from top x to bottm x
                
                #xPlaneMin, xPlaneMax = nPml+1, self._sizeBgn - (nPml+1) #deb
                addPlaneSocXY(grid, xPlaneMin, xPlaneMax, periodSoc = periodTime
                              , amplitude = ampPlaneSoc)#, pmlSize = self._pmlBgn) #modify grid!
                
            elif regPlaneSoc == 2: # propagates (k vector ||) along of z and does not depends on y,x
                 #OK, initially the front (|| to y and ||  to x) is localized in the top of z and this front and latter front propagates (k vector ||) along of z
                 # from top z to bottm z
                
                #xPlaneMin, xPlaneMax = nPml+1, self._sizeBgn - (nPml+1) #deb
                zPlaneMin, zPlaneMax = nPml+1, nPml+1
                addPlaneSocZY(grid, zPlaneMin, zPlaneMax, periodSoc = periodTime
                              , amplitude = ampPlaneSoc) #, pmlSize = self._pmlBgn) #modify grid!

        if thisDeb == True: print(f'\n After ins. ===>>> numPlaneSocs={len(mutchesSocList(grid.sources, fdtd.PlaneSource))}')

        return grid
    # - - - - - - - - - CalcPoynting- - - - - - - - -
    def CalcPoynting(self, x, y, z):
        shX = np.shape(self._ex)
        if x >= shX[0] or y >= shX[1] or z >= shX[2]:
            return [0, 0, 0]
        E = [self._ex[x, y, z], self._ey[x, y, z], self._ez[x, y, z]]
        H = [self._hx[x, y, z], self._hy[x, y, z], self._hz[x, y, z]]
        poyntg = VectCross(E, H)  # [E x H]
        # for (int i = 0; i < 3; i++) pntg[i] *= c00; // c*[E x H]
        return poyntg  # CalcPoynting
    # - - - - - - - - CalcTotalPoyntVectorInSurface - - - - - - - - - -
    def CalcTotalPoyntVectorInSurface(self, m, ch):
        n0 = np.shape(self._ex)[0] - 0  # .GetLength(0)
        n1 = np.shape(self._ex)[1] - 0  # .GetLength(0)
        n2 = np.shape(self._ex)[2] - 0  # .GetLength(0)
        # print(f'Entering CalcTotalPoyntVectorInSurface, n={n}')
        PntTotal = [0, 0, 0]

        for u in range(n0):
            # for v in range(n1):
            for v in range(n0):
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
        
# - - - - - - - CreateStructAndSocs - - - - - - - - - -
    def CreateStructAndSocs(self, gridLoc, NSoc, indRefr, periodSoc, info="info", SocsInfo="Random"):
        # if 1: #structurs
        isDebug = self._isDebug
        seed0 = int(self._seed * 1)
        # lenObj = 10 + 2 #!OK
        lenObj = self._diamExt  # 10 + 5 #!!debug
        ii0 = 7
        #ii1 = ii0 + lenObj
        #iStep = 15
        jj0 = 7
        #jj1 = jj0 + lenObj
        #jStep = 15

        if 1:  # geom == 4: #CreateWalledCylinders Drude, OK!!
            [gridLoc, infoGeneral3D] = self.CreateWalledCylinders( #OK!
                gridLoc, lenObj, indRefr, info, isDrude=True
            )
            
        #randRegime = self._randRegim

        if NSoc == 2:  # two QD
            # spaceShift = [10, 30, 10] #OK!
            spaceShift = self._spaceShift  # [0, 30, 0] #OK!
            [gridLoc, NSoc, NSocsOutCyls] = GenerateTwoQD(
                NSouce=NSoc,
                grid=gridLoc,
                periodSoc=periodSoc,
                seed=seed0,
                ampls=[self._ampl1, self._ampl2],
                spaceShift=spaceShift,
            )
        else:  # NSoc != 2
            if gridLoc.Nx == gridLoc.Nz: # Nx == Nz

                if self._useRandSocs == True:
                    (gridLoc, NSoc, NSocsOutCyls) = GenerateRandomSocs3D(
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, randRegime=self._randRegim \
                            , dltShft = self._pmlBgn + self._iShiftCNT
                )
                
                if self._useRandCylSocs == True:
                    a0 = float(self.strGeomSocInfoArr[1])
                    [gridLoc, NSoc, NSocsOutCyls] = GenerateCicleSocs3D( #circ socs
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT \
                            , disp=50, rXY=self.GeomSocsPar, regimSocs="RandCyl", a0=a0, isSocsOnlyOut_CNT = self.isSocsOnlyOut_CNT
                    )

                if self._useCassiniSocs == True:
                    # if len(self.strGeomSocInfoArr) > 2:
                    #    a0 = float(self.strGeomSocInfoArr[2])
                    # else:
                    #    a0=10  
                    
                    # [gridLoc, NSoc, NSocsOutCyls] = GenerateCicleSocs3D( #circ socs
                    #     NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT \
                    #         , disp=50, radXY=self.GeomSocsPar, regimSocs="Cassini",scaleInXY=a0, isSocsOnlyOut_CNT = self.isSocsOnlyOut_CNT
                    # )     

                                        # if len(self.strGeomSocInfoArr) > 2:
                    #    a0 = float(self.strGeomSocInfoArr[2])
                    # else:
                    #    a0=10  
                    
                    # [gridLoc, NSoc, NSocsOutCyls] = GenerateCicleSocs3D( #circ socs
                    #     NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT \
                    #         , disp=50, rXY=self.GeomSocsPar1, regimSocs="Cassini", a0=a0, isSocsOnlyOut_CNT = self.isSocsOnlyOut_CNT
                    # )     

                    lStr = len(self.strGeomSocInfoArr)
                    if lStr==3:                        
                        a0 = float(self.strGeomSocInfoArr[2])
                        disp = 50
                    elif lStr==4:
                        a0 = float(self.strGeomSocInfoArr[2])
                        disp = float(self.strGeomSocInfoArr[3])     
                    
                    [gridLoc, NSoc, NSocsOutCyls] = GenerateCicleSocs3D( #circ socs
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc, seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT \
                            , disp=disp, radXY=self.GeomSocsPar, regimSocs="Cassini", scaleInXY=a0, isSocsOnlyOut_CNT = self.isSocsOnlyOut_CNT
                    )     


#+++++++++++++++++++++++++++++++++++++++++++++++++++++

            else: # Nx != Nz general case
                if self._useSocsInCyls == False:
                    [gridLoc, NSoc, NSocsOutCyls] = GenerateRandomSocsNxNz( #random socs$
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc,
                        seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT
                    )
                else:
                    [gridLoc, NSoc, NSocsOutCyls] = GenerateCicleSocsNxNz( #circ socs$
                        NSouce=NSoc, grid=gridLoc, periodSoc=periodSoc,
                        #seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT, disp=50, rXY=20, isSocsOnlyOut_CNT = self.isSocsOnlyOut_CNT
                        seed=seed0, dltShft = self._pmlBgn + self._iShiftCNT, disp=50, rXY=20
                    )

            # NSocsOutCyls is number of sources beyond of the material objects of grid (cylinders)
        ic(NSoc)
        ic(NSocsOutCyls)
        # print(f'At t=0 the number of random sources + central source = {len(grid.sources)}.')
        print(f"Init  sources = {NSoc},  number of  sources out of cyls = {NSocsOutCyls}.")
        print(f"{NSocsOutCyls=}\n")
        self._NSocsOutCyls = NSocsOutCyls
        NSoc = len(gridLoc.sources)
        ic(NSoc)
        # tmp = gridLoc.objets[0].get_dx()

        return [gridLoc, NSoc]  # CreateStructAndSocs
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
        i_aYSum_list,
        i_aZSum_list,
        socCurrentPowerList,
        tOff,
        t0,
        tFin,
    ):
        yInit = []
        # print ('\n-----------------------------------------------------------\n')
        j = 0
        ic(nSocs)
        #------------------------------- for all the sources ---------------------------
        for j1 in range(0, nSocs):  # for all the sources  , OKO
            ic(j1)
            # for j1 in range(0, nSocs-1): # debug,for all the sources
            # print(f'{j1=}, {j=}') #, end='\r')
            # if grid.sources[j1].name == "planeSoc": #plane?
            #     socCurrentPowerList.append(7)
            #     continue
            isTypePlaneSoc = False
            #if (type(grid.sources[j1]) == "fdtd.sources.PlaneSource"):
            # if grid.sources[j1].name == "linesource":
            #     print(f"At {j1} is {type(grid.sources[j1])}")
            #     isTypePlaneSoc = True
            #print(f"At {j1} is {type(grid.sources[j1])}")

            xx, yy, zz = (
                grid.sources[j1].x,
                grid.sources[j1].y,
                grid.sources[j1].z,
            )  # get j-source [there are exactly nSocs sources!]

            # if zz <= self._shftSun10:
            #     continue  # these are sun-simulating souces
            if j >= self._NSocsOutCyls:
                break
            # if self._regPlaneSoc > 0:
            #     j = j + 1
            else:
                j = j1
            # if (self._numPlaneSocs == 0 and  j >= self._NSocsOutCyls):
            #     break
            vectorField = grid.E[xx, yy, zz]  # get field value in the position of j-source position
            if t > tOff:  # take off sources
                #!!vectFieldInPosSoc = np.zeros_like(vectFieldInPosSoc)
                ColorPrintM(f"\r{t=}>{tOff}, so in points of socs: vectFieldInPosSoc = 0, laserFact={self._ampLaserSoc}!",sEnd="\r")
                self._ampLaserSoc = 0.0 # deb!!

            # if (
            #     np.isnan(vectorField[0].all()) == True
            #     or np.isnan(vectorField[0].all()) == True
            #     or np.isnan(vectorField[0].all()) == True
            # ):
            if isTypePlaneSoc == True:
                continue
            # else:
            #     if (
            #         np.isnan(vectorField[0]) == True
            #         or np.isnan(vectorField[0]) == True
            #         or np.isnan(vectorField[0]) == True
            #     ):
            #         ColorPrintR(f"t={t}, vectorField[0]={vectorField[0]}")
            #         vectorField = [0.0, 0.0, 0.0]
            #         ColorPrintY(str(vectorField[0]))
            # solution eq. for P,i,N vs tIntern at fixed E:
            # print(f'Init ODE: t0={t0},tFin={tFin},yInit[14]={yInit[14]:.4},yInit[15]={yInit[15]:.4}')
            # - ODE --->>
            yInit[:] = yInitArray[:, j]
            tol = 1e-10
            result_odeint = equation4lvl.MainEquation4lvl(
                vectorE=vectorField,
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
            i_aYSum_list.append(i_aYCurr_list)
            i_aZSum_list.append(i_aZCurr_list)

            ampSocVect = np.zeros((3))
            cosRand = 1
            if 0:  # without field, debug
                amp = self._ampLaserSoc * t
                socCurrentPowerList.append(amp)  # debug
            else:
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

            if 0:
                n = len(grid.objects)
                tmp = grid.objects[0]
                # tmp2 = tmp._DrudeObject1__A
                tmp3 = tmp._DrudeObject1__jqp
                tmp4 = tmp._DrudeObject1__jqp[int(n / 2)]

                max_jqp = np.max(tmp3)
                min_jqp = np.min(tmp3)
                # print__Jqp(grid,'print__Jqp')
                # print__EE1(grid,'print__EE1')
        # - - - - - - end loop for j all socs
        return tIntern1  # CalcFieldInSocPos

    # region aux
    # --------------__repr__----------------
    # def __repr__(self):
    #     return (
    #         f"{self.__class__.__name__}(period={self.period}, "
    #         f"power={self.power}, phase_shift={self.phase_shift}, "
    #         f"name={repr(self.name)})"
    #     )
    # - - - - - - - - __str__ - - - - - - - - - - - - - - - -
    def __str__(self):
        return self.ToString()

    # - - - - - - - - To String - - - - - - - - - - - - - - - -
    def ToString(self):
        # s = "    " + repr(self) + "\n"
        # x = f"[{self.x[0]}, ... , {self.x[-1]}]"
        # y = f"[{self.y[0]}, ... , {self.y[-1]}]"
        # z = f"[{self.z[0]}, ... , {self.z[-1]}]"
        # s += f"        @ x={x}, y={y}, z={z}\n"

        sOut = (
            f"LengthScale={self._LengthScale}" + f", indRefr={self._indRefr}"
            f", sizeXYBgn={self._sizeBgn}"
            f", pmlBgn={self._pmlBgn}"
            f", hCyl={self._hCyl}"
            f", drudeSigmaE={self._drudeSigmaE:.2e}"
            f", drudeGammaE={self._drudeGammaE:.2e}"
            f", drudeOmegaP={self._drudeOmegaP:.2e}"
            f", iStepC={self._iStepC}"
            f", jStepC={self._jStepC}"
            f", drudeOmegaPh={self._drudeOmegaPh}"
            f", seed={self._seed}"
            f", tFin={self._tFin}"
            f", randRegime={self._randRegim}"
            f", zBgn={self._zBgn}"
            f", drudeEpsInfinRel={self._drudeEpsInfinRel}"
            f", drudeMuInfinRel={self._drudeMuInfinRel}"
            f", dim={self._dim}"
            f", NSoc={self._NSoc}"
            f", Nz={self._Nz}"
            f", width={self._width}"
            f", tOff={self._tOff}"
            f", animFld={self.animFld}"
            # f', diExt={self._diExt}'
            f", wlengthSoc={self._wlengthSoc}"
            f", saveMLab={self._isSaveMLab}"
            f", regPlaneSoc={self._regPlaneSoc}"
            f", ampPlaneSoc={self._ampPlaneSoc:.1e}"
            f", polarField={self._polarField}"
            f", orient={self._orient}"
        )
        return sOut + "\n"

    # - - - - - SaveToMLab - - - -
    def SaveToMLab(self, infoFName: str):
        pathInfo = "C:/tmp/"
        # fName = "MyFile"+infoFName+".mat"
        fName = "File_" + infoFName + ".mat"
        # fName = "File_"+infoFName+"_"+str(self._dim)+"D.mat"
        fName = pathInfo + fName
        mdict = {
            "LengthScale": self._LengthScale,
            "indRefr": self._indRefr,
            "sizeXYBgn": self._sizeBgn,
            "pmlBgn": self._pmlBgn,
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
            "zHigh": self._zHigh,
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
            "FieldEnerAverTotList": self._FieldEnerAverTotList
            # self._FieldEnerTotList = FieldEnerTotList
            #             self._FieldEnerAverTotList =
            ,
            "listOmegaP": self._listOmegaP,
            "listIPR": self._listIPR,
            "istLocalis": self._listLocalis,
            "list_JqpTotal": self._list_JqpTotal,
            "list_JqpTotalAver": self._list_JqpTotalAver,
            "diffsAllWpCorrs": self.diffsAllWpCorrs,
            "hasCalcIPR": self._hasCalcIPR,
            "hasCalcElCurrentCNT": self._hasCalcElCurrentCNT,
            "t2ListList": self._t2ListList,
            "IntensTotListList": self._IntensTotListList,  # , 'IntenSmoothed' : self._IntenSmoothed
            "omegaA": self._omegaA,
            "i_aX": self._i_aXArray,
            "i_aY": self._i_aYArray,
            "i_aZ": self._i_aZArray,
            "P_aX": self._P_aXArray,
            "P_aY": self._P_aYArray,
            "P_aZ": self._P_aZArray,
            "fieldInCenter": self._fieldInCenter,
            "xf": self._xf,
            "yfN1": self._yfN1,
            "yfP_aX": self._yfP_aX,
            "PlotPopulForAllSocs": self._PlotPopulForAllSocs,
            "PlotPolarisdForAllSocs": self._PlotPolarisdForAllSocs,
            "NSocsOutCyls": self._NSocsOutCyls,
            "p_absAverT": self._p_absAverT,
            "i_absAverT": self._i_absAverT            
        }
        # os.path.splitext("/path/to/some/file.txt")[0] ---> /path/to/some/file
        fName = os.path.splitext(fName)[0]  # without extention
        fName = ChangeFileName(fName, exten=".mat")
        scipy.io.savemat(fName, mdict)
        ColorPrintR("Saved: " + fName)
   

    # endregion

    # - - - - - - - FinalSaveFiles - - - - - - - - - -
    def FinalSaveFiles(self, hasSaveCSV, hasCalcIPR, hasCalcElCurrentCNT, EnerTotal3D):
        print("\nEntering FinalSaveFiles:\n")
        #nReduceSize = 2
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
                fNameSaveCntIpr11 = f"IPR_WpSd{int(seed)}NSoc{self._NSoc}_{self._NSocsOutCyls}_tFin{self._tFin}_3D_"
            if hasCalcElCurrentCNT == True:
                fNameSaveCntIpr11 = f"JQP_WpSd{int(seed)}NSoc{self._NSoc}_{self._NSocsOutCyls}_tFin{self._tFin}_3D_"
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
            #self.diffsAllWpCorrs = list_diffWpCorr
        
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

        if self._isSaveMLab == True:  # save to MLav mat
            self.SaveToMLab(infoFName=self._fNameClass + "FromMain3D")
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

            a1, b1 = 0.1, 20
            print(f"Init guess: {a1=:.3g}, {b1=:.3g}")
            guess = [a1, b1]
            [aApr, bApr, perr] = CalcFitting(xLog, yy, "******", guess)
            self._fittingRes = aApr, bApr
            # [a1, b1] = aApr, bApr
            #sInfo = f"After CalcFitting finally: {aApr=:.3g}, {bApr=:.3g}, omega_c=exp(b1)={np.exp(bApr):.3g}"
            sInfo = f"After CalcFitting finally: {aApr=:.3g}, {bApr=:.3g}, omega_c=exp(b1)={np.exp(bApr):.3g}, {perr=}"
            print(sInfo)
        if 1:  # save files omegas, IPR/JQP
            tl0 = f"{seed=}_NSoc={self._NSoc}_{self._NSocsOutCyls}_tFin{self._tFin}_wlng={self._wlengthSoc},{hCyl=}_"
            tl1 = "omegas_" + tl0

            fn = tl1 + flExten # + "3D.dat"
            fn = ChangeFileName(fn, exten = "3D.dat")
            np.savetxt(fn, self._omegas)
            print("\tSaved: " + fn)
            if hasCalcIPR == True:
                tl2 = "IPR_" + tl0
            if hasCalcElCurrentCNT == True:
                tl2 = "JQP_av" + tl0
            fn = tl2 + flExten # + "3D.dat"
            fn = ChangeFileName(fn, exten = "3D.dat")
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
            #+ f"sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin},$\lambda$={self._wlengthSoc},{hCyl=},{self._polarField},{self._orient}"
            + f",sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin}"
            + f",lmb={self._wlengthSoc},{hCyl=},{self._polarField},{self._orient}"
            + f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]"            
        )
        plt.title(thisTitle, fontsize = 10)

        plt.grid(True)

        if 1:
            if hasCalcIPR == True:
                fn = f"IPR vs Wp {seed=},NSoc={self._NSoc}[{self._NSocsOutCyls}],wlng={self._wlengthSoc}"
            if hasCalcElCurrentCNT == True:
                fn = f"J_av_vsWp,sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},wlng={self._wlengthSoc}"
            fn = fn + f"_{hCyl=}_3D_"
            filePath = ChangeFileName(fn)
            plt.savefig(filePath)
            print(f"\tSaved: {filePath}")
        plt.show()
        # endregion

        print("\nLeaving FinalSaveFiles.\n")
        return [x0Omega, y, sInfo]

# - - - - - - - - - - -  - - - - - - - - - - - - - - - - - - - - - - - -
    def MainWpCalc_3D(self, whatCalc):                     
            #from tkinter import messagebox
            # pSymb="p"
            #pSymb = ""
            self.whatCalc = whatCalc
            SPEED_LIGHT: float = 299_792_458.0  # [m/s] speed of light
            start_time = time.time()
            t0 = time.time()
            t0a = time.time()
            listIPR = []
            listLocalis = []
            listOmegaP = []
            list_JqpTotal = []
            list_JqpTotalAver = []
            list_diffWpCorr=[]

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
            #nReduceSize = 2
            #randRegime = 1
    
            # start_time = time.time()
            
            textToShow = f"tFin={self._tFin}, saveMLab={self._isSaveMLab}, NSoc={self._NSoc}, choiseOfRegime={self._choiseOfRegime}" \
            + f"\nstrGeomSocInfoArr={self.strGeomSocInfoArr}, diamExt={self._diamExt}, width={self._width}" \
            + f"\nseed={self._seed}, sizeBgn={self._sizeBgn}, hCyl={self._hCyl}, whatCalc={self.whatCalc}" \
            + f"\n\nchoiseOfRegime={self._choiseOfRegime}, numCylsInX={self._numCylsInX}, numCylsInY={self._numCylsInY}" \
            + f"\niStepC={self._iStepC}, jStepC={self._jStepC}, jShiftCNT={self._jShiftCNT}" \
            + f"\n{isParallel=}, {nThreads=}"\
            + f"\ndrudeOmegaP={self._drudeOmegaP:.2e}, wlengthSoc={self._wlengthSoc},omegaA={self._omegaA}" \
            + f"\ndim={self._dim}, regPlaneSoc={self._regPlaneSoc}, ampPlSocs={self._ampPlaneSoc:.2e}"

            print("textToShow=\n"+textToShow)
            sg.theme("Dark Blue 8")
            sg.popup_no_buttons("Information. Use:", textToShow, keep_on_top=True, non_blocking=True,relative_location = (650,270))            
                       
            answer = sg.popup_yes_no("Question", "Do you want to execute Main-3D?",relative_location = (250,270))
            if answer == "No":
                        sys.exit("\nExit Main.\n")
            
            #t0a = time.time()
            if isParallel == True:
                        # - - - - - - - - - - - - - - - -
                        def f1(x,par):
                                    results = [pool.map(self.SimpleCalcJqp, x)]
                                    return results[0]    
                        
                        import multiprocessing as mp
                        n_cpu = mp.cpu_count()
                        # n_cpu = 2
                        # nThreads = n_cpu
                        # nThreads = 2+3
                        #isCalcDetail = True
                        isCalcDetail = False
                        n100 = 10-0
                        #n100 = 30-0
                        print(f"{isCalcDetail=}, {n100=}")
                        print(f"Number of cpu: {mp.cpu_count()}, {nThreads=}")
                        pool = mp.Pool(processes=nThreads + 1)
                        self._showProgress = False

                        if 1:
                                ln10 = np.log(10) 
                                # x1,x2,x3,x4 = 9,11.5,13,15
                                # n1,n2,n3 = 5, 7*2, 5    
                                x1,x2,x3,x4 = 9,11,13,15
                                n1,n2,n3 = 5+1, 16, 5 #OK   
                                #n1,n2,n3 = 5-4, 16-12, 5-3 #debug    !!??
                                omegas = MakeLinSpaceAll (x1, x2, x3, x4, n1, n2, n3)

                        omegas = np.exp(omegas*ln10)
                        omegas = omegas.flatten()                    
                        print(f"{omegas=}, {len(omegas)}")       

                        if hasCalcIPR == True:
                                    results = [pool.map(self.SimpleCalcIPROld, omegas)]  # range(10)))]
                        
                        if isCalcDetail == True: # 1-- detailed
                                    ln10 = np.log(10)           
                                    
                                    #omegas=[9,9.5, 10,10.5, 11,11.5, 12,12.5, 13,13.5, 14]            
                                    omegas=np.linspace(9, 14, n100)                        
                                    omegas = np.array(omegas)                                                
                                    omegas = np.exp(omegas*ln10)
                                    omegas = omegas.flatten()

                                    print(f"{omegas=}, {len(omegas)}")
            
                        if hasCalcElCurrentCNT == True:
                                    results = [pool.map(self.SimpleCalcJqp, omegas)]     

                        if isCalcDetail == True: # 2-- detailed
                                    nDetail = 16
                                    regPlaneSoc = self._regPlaneSoc
                                    y77 = (results[0])
                                    xAll,yAll = CalcArrWithDetails(omegas,y77,f1,nDetail=nDetail, regPlaneSoc=regPlaneSoc)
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

                        for i in range(points):
                            if hasCalcIPR == True:
                                    ipr = results[0][i][0]
                                    listIpr.append(ipr)
                                    l_loc = results[0][i][1]
                                    listL_locs.append(l_loc)

                            if hasCalcElCurrentCNT == True:
                                    JqpTotal = results[0][i][0]
                                    list_JqpTotal.append(JqpTotal)
                                    JqpTotalAver = results[0][i][1]
                                    list_JqpTotalAver.append(JqpTotalAver)
                                    diffWpCorr3 = results[0][i][2]
                                    list_diffWpCorr.append(diffWpCorr3)

                        if 1:
                            #print(results)
                            # if hasCalcIPR == True:
                            #         print(listIpr)
                            #         print(listL_locs)

                            if hasCalcElCurrentCNT == True:
                                    # print(list_JqpTotal)
                                    # print(list_JqpTotalAver)
                                    self._list_JqpTotal = list_JqpTotal
                                    self._list_JqpTotalAver = list_JqpTotalAver

                       
                        EnerTotal3D = np.zeros((10,10,10)) #debug

                        isShowCorrel = self.whatCalc == "Corr vs Wp"
                        if isShowCorrel == True:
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
                                
                                xx = np.array(xx); x0,x1 = 1.3e11, 2.0e12

                                ColorLines(xx,yy1,x0,x1,1,'01-02')
                                ColorLines(xx,yy2,x0,x1,2,'01-03')
                                ColorLines(xx,yy3,x0,x1,3,'12-23')
                                ColorLines(xx,yy4,x0,x1,4,'01-12')
                                ColorLines(xx,yy5,x0,x1,5,'01-23')
                                ColorLines(xx,yy6,x0,x1,6,'02-12')
                                ColorLines(xx,yy7,x0,x1,7,'02-23')
                                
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
                            f"NSc={self._NSoc}_{self._NSocsOutCyls},Nz={self._Nz},tF={self._tFin},hCl={self._hCyl}"
                            #+ f",lmb={self._wlengthSoc},hCl={self._hCyl},pol={self._polarField},orien{self._orient}"
                            + f",lmb={self._wlengthSoc},clc={self.whatCalc[:4]},gem={self.GeomSocsName[:4]}"
                            + f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]" )
                            plt.title(thisTitle, fontsize = 10)
                            if 1:                                 
                                fn = f"Corr_vsWp,sd={self._seed},NSc={self._NSoc}_{self._NSocsOutCyls}_gauss,wlng={self._wlengthSoc}"

                                fn = fn + f"_{self._hCyl=}_3D_"
                                filePath = ChangeFileName(fn)                                
                                plt.savefig(filePath)
                                print(f"\tSaved: {filePath}")
                                plt.show()                        
                                    
                        print("Done parallel.\n")
                        # sg.popup_no_buttons_cancel()
                        # - - - - end for ii,omegaP in enumerate(omegas):
                        # sg.one_line_progress_meter_cancel()
                        # plt.show()
        # endregion
       
        #self.PlotPermittivityInPlane(
        # end else no paral
    # end if isParallel == True:        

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

            # x0Omega = x
            xLog = np.log(x)
            # from scipy.ndimage.filters import gaussian_filter1d # smoosing IPR vs omega
            from scipy.ndimage import gaussian_filter1d  # smoosing IPR vs omega
            from scipy import special

            ySmoothed = gaussian_filter1d(y, sigma=1.25 - 0.05)
            if 0:
                        plt.plot(xLog, y, "--o", label="data")
                        plt.plot(xLog, ySmoothed, "-*", label="gauss")
            else:  # return to exp scale for w_p
            # https://stackoverflow.com/questions/1735025/how-to-normalize-a-numpy-array-to-within-a-certain-range
                        y = np.array(y)  # convert list to array

                        #Rescale to [0,1]:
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
                        #isErf = True
                        isErf = False
                        if 1:
                                    a01 = 2e3
                                    a02 = 0.86 / a01
                                    # d02 = 2.97 / a01
                                    # c02 = -a02 * 2.45 + 2.97 / 2e3

                                    # b02 = 27.6
                                    aApr, bApr = self._fittingRes
                                    expB02 = np.exp(bApr)
                                    #expB02 = 1.05e12
                                    bb02 = np.log(expB02)
                                    #             f2 = a02*(erf(xLog-bb02)+1);
                                    ww =1 #self._tFin / 150
                                    if isErf==True:
                                        f2 = a02*(special.erf((xLog-bb02)/ww**2)+1)
                                        txtLabel = "(Erf+1)"
                                    else:    
                                        f2 = a02*0.5*(np.tanh((xLog-bb02)/ww**2)+1)
                                        txtLabel = "(tanh+1)/2"
                                    #f2 = a02 * 0.5 * (np.tanh(np.log(x / expB02) / ww**2) + 1)
                                    erfFun = f2
                                    erfFunNormal = erfFun / np.max(erfFun)  # normal
                                    # plt.plot(np.exp(xLog), erfFun,'-*', label='erf' )
                                    plt.plot(np.exp(xLog), erfFunNormal, "-*", label=txtLabel)
                                    # plt.plot(x0Omega, erfFun,'-*', label='erf' )
                        plt.xscale("log")
            plt.title(f"Spline Curve Using gaussian_filter1d")

            plt.xlabel(r"$\omega_p$")
            if hasCalcIPR == True:
                        plt.ylabel("IPR")
                        thisTitle = f"IPR vs w_p"
            if hasCalcElCurrentCNT == True:
                        plt.ylabel("Jqp_av")
                        thisTitle = f"Jqp_av vs w_p"
            # thisTitle = thisTitle + f', {seed=},NSoc={self._NSoc}[{self._NSocsOutCyls}], {Nz=},tFin={self._tFin},$\lambda$={self._wlengthSoc}'
            # thisTitle = (
            #     thisTitle
            #     #+ f"sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin},$\lambda$={self._wlengthSoc},hCyl={self._hCyl}"
            #     + f"sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin},lmb={self._wlengthSoc},hCyl={self._hCyl}"
            # )
            thisTitle = (
                        thisTitle
                        #+ f"sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin},$\lambda$={self._wlengthSoc},{hCyl=},{self._polarField},{self._orient}"
                        + f",sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},Nz={self._Nz},tFin={self._tFin}"
                        + f",lmb={self._wlengthSoc},hCl={self._hCyl},pol={self._polarField},orien{self._orient}"
                        + f",pln={self._regPlaneSoc}[{self._ampPlaneSoc:.2e}]"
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
                                    fn = f"IPR vs Wp {seed=},NSoc={self._NSoc}[{self._NSocsOutCyls}]_gauss, wlmb={self._wlengthSoc}_3D_"
                        if hasCalcElCurrentCNT == True:
                                    # fn = f'JQP_av vs Wp {seed=},NSoc={self._NSoc}[{self._NSocsOutCyls}]_gauss, wlmb={self._wlengthSoc}_3D_'
                                    # thisTitle = thisTitle + f'sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls},{Nz=},tFin={self._tFin},$\lambda$={self._wlengthSoc},hCyl={self._hCyl}}'
                                    fn = f"J_av_vsWp,sd={seed},NSoc={self._NSoc}_{self._NSocsOutCyls}_gauss,wlng={self._wlengthSoc}"

                                    fn = fn + f"_{self._hCyl=}_3D_"
                                    filePath = ChangeFileName(fn)
                        filePath = ChangeFileName(fn)
                        plt.savefig(filePath)
                        print(f"\tSaved: {filePath}")
            print("\nLeaving FinalPlotting.\n")
            plt.show()
            # - - - - - - - - endFinalPlotting - - - - - - - - - - -