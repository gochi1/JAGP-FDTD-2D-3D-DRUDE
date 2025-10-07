#region import
import itertools
import sys
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import addcopyfighandler
from pathlib import Path
from scipy.optimize import curve_fit

# from fdtdDrudeClass_4 import ColorPrintG,ColorPrintY,ColorPrintR,ColorPrintC,ColorPrintM, IndexTracker
# from fdtdDrudeClass_4 import DrudeObject1, MetamaterialObject1
# from fdtdDrudeClass_0b import DrudeObject2, MetamaterialObject2, UseDrudeDispersion, UseMetamatDispersion
# from fdtdMetamatClass_3c import MetamaterialObject
# https://stackoverflow.com/questions/17704244/writing-python-lists-to-columns-in-csv
# https://www.geeksforgeeks.org/how-to-set-tick-labels-font-size-in-matplotlib/


import fdtd
import os
import random
import numpy as np
from numpy import linalg as LA

# import sys
import time
from colorama import Fore, Back, Style
import json
import scipy.io
import asyncio
from cl_NR_pyFuncs_17c import NR_Tsp
from scipy.ndimage import gaussian_filter
#endregion
# - - - - - - - - ParsToFloat- - - - - - - - - - - - -
def ParsToFloat(csv_line, cnt=5):
    #res0a=[1.0, 2.0, 3.1, None, None]
    res = csv_line.split(sep=",")
    res0 = []
    for i in range(1,cnt):
        if (i<len(res)):        
            res0.append(float(res[i].strip()))
        else:
            res0.append(None)
    return res0
# - - - - - - - - dB_map_2D_1- - - - - - - - - - - - -
def dB_map_2D_1(block_det=None, choose_axis=2, interpolation="spline16", ttl="New tittle"):
    """
    Displays detector readings from an 'fdtd.BlockDetector' in a decibel map spanning a 2D slice region inside the BlockDetector.
    Compatible with continuous sources (not pulse).
    Currently, only x-y 2D plot slices are accepted.

    Parameter:-
        block_det (numpy array): 5 axes numpy array (timestep, row, column, height, {x, y, z} parameter) created by 'fdtd.BlockDetector'.
        (optional) choose_axis (int): Choose between {0, 1, 2} to display {x, y, z} data. Default 2 (-> z).
        (optional) interpolation (string): Preferred 'matplotlib.pyplot.imshow' interpolation. Default "spline16".
    """
    from tqdm import tqdm

    if block_det is None:
        raise ValueError(
            "Function 'dBmap' requires a detector_readings object as parameter."
        )
    if len(block_det.shape) != 5:  # BlockDetector readings object have 5 axes
        raise ValueError(
            "Function 'dBmap' requires object of readings recorded by 'fdtd.BlockDetector'."
        )

    # TODO: convert all 2D slices (y-z, x-z plots) into x-y plot data structure

    plt.ioff()
    plt.close()
    a = []  # array to store wave intensities
    for i in tqdm(range(len(block_det[0]))):
        a.append([])
        for j in range(len(block_det[0][0])):
            temp = [x[i][j][0][choose_axis] for x in block_det]
            a[i].append(max(temp) - min(temp))

    #print(f"Before dB: {a.min()=}, {a.max()=}")
    peakVal, minVal = max(map(max, a)), min(map(min, a))
    minVal = minVal +1e-25 if minVal==0 else minVal

    print(f"Before dB: {peakVal=}, {minVal=}")
    print(
       "Peak at:",
       [
           [[i, j] for j, y in enumerate(x) if y == peakVal]
           for i, x in enumerate(a)
           if peakVal in x
       ],
    )
    a = 10 * np.log10([[y / minVal for y in x] for x in a])
    print(f"{a.min()=}, {a.max()=}")

    plt.title(ttl, fontsize=10-1)
    smoothed = gaussian_filter(a, sigma=1.0)
    plt.imshow(a, cmap="inferno", interpolation=interpolation)
    cbar = plt.colorbar()
    cbar.ax.set_ylabel("dB scale", rotation=270)
    
    plt.show()
# - - - - - - WriteDynamicsBgn - - - - - - - - - -
def WriteDynamicsBgn(grid,simfolder):
            # simfolder = grid.save_simulation("Lenses")  # initializing environment to save simulation data
            # print(simfolder)

            with open(os.path.join(simfolder, "gridBgn.txt"), "w") as f:
                f.write(str(grid))
                #wavelength = 3e8/grid.source.frequency
                soc0 = grid.sources[0]
                periodSoc = soc0.period
                freqSoc0 = soc0.frequency
                wavelength = 3e8/freqSoc0

                wavelengthUnits = wavelength/grid.grid_spacing
                GD = np.array([grid.x, grid.y, grid.z])
                gridRange = [np.arange(x/grid.grid_spacing) for x in GD]
                objectRange = np.array([[gridRange[0][x.x], gridRange[1][x.y], gridRange[2][x.z]] for x in grid.objects], dtype=object).T
                f.write("\n\nGrid details (in wavelength scale):")
                f.write("\n\tGrid dimensions: ")
                f.write(str(GD/wavelength))
                f.write("\n\tSource dimensions: ")
                
                f.write(str(np.array([soc0.x[-1] - soc0.x[0] + 1, soc0.y[-1] - soc0.y[0] + 1, soc0.z[-1] - soc0.z[0] + 1])/wavelengthUnits))
                f.write("\n\tObject dimensions: ")
                f.write(str([(max(map(max, x)) - min(map(min, x)) + 1)/wavelengthUnits for x in objectRange]))
# - - - - - - CalcCcorSEM_EDOF - - - - - - - - - -
def CalcCcorSEM_EDOF(sigX,sigY):
                npts = len(sigX)
                ccov = np.correlate(sigX - sigX.mean(), sigY - sigY.mean(), mode='full')
                ccor = ccov / (npts * sigX.std() * sigY.std())
                return ccor
# - - - - - - - RescaleTo0_1- - - - - - - - -
def RescaleTo0_1(y):
                        # https://www.geeksforgeeks.org/numpy-ptp-in-python/
    yRangeBgn = np.ptp(y)  # max value – min value
                        # Syntax : ndarray.ptp(arr, axis=None, out=None)
                        # Return : Range of the array (a scalar value if axis is none) or array with range of values along specified axis.
    yNormal = (y - np.min(y)) / yRangeBgn  #!!Range = max value – min value.
    return yNormal
# - - - - - - Compare2- - - - - - - - -
def Compare2(iPh_corrList1=None, iPh_corrList2=None):            
            absDiffArrXY = np.linalg.norm(iPh_corrList1-iPh_corrList2)
            #absDiffXX = np.sum(absDiffArrXX) # sum |ACF| for/at all lags!
            absDiffXY = np.sum(absDiffArrXY) # sum |CF| for all lags!
            #print(f"\tCompare: {absDiffXX=:.3e}, {absDiffXY=:.3e}\n")
            return absDiffXY        
# - - - - - - - CalcPhotCurrForAllSocsSimple- - - - - - - - - - - - - - -
def CalcPhotCurrForAllSocsSimple2(nSocs, i_aXSum_list, i_aYSum_list, i_aZSum_list, tAll, tIntern1):
        ColorPrintY("Entering to CalcPhotCurrForAllSocsSimple2:")
        i_axListPlt, i_ayListPlt, i_azListPlt = [],[],[]        
        AllPlots = []
        
        #for kNumPlot, kk in enumerate(range(nSocs)):
        for kk in range(nSocs):
            print(f"\nkk = {kk} from {nSocs}")

            kk1 = kk
            for _ in range(max(tAll) + 0):  # insert t-list for all intervals:
                i_axListPlt.extend(i_aXSum_list[kk1]) # i_x for 1st,... emitter for all t-intervals
                i_ayListPlt.extend(i_aYSum_list[kk1]) # i_y for 1st,... emitter
                i_azListPlt.extend(i_aZSum_list[kk1]) # i_z for 1st,... emitter
                kk1 += nSocs

            AllPlots.extend((i_axListPlt, i_ayListPlt, i_azListPlt))
            ll3 = len(i_axListPlt)
            tIntern1a = tIntern1[:ll3]            
                    
            i_axListPlt = []
            i_ayListPlt = []
            i_azListPlt = []  # clear
        # --end for kk  

        #i_absAverT_arr=[]  
        i_abs=[]  
        if 0:
            i_abs = np.sqrt(
                    i_axListPlt ** 2+i_ayListPlt ** 2 + i_azListPlt ** 2                    
                )
                
            #print("Calc.calcAverageArrayTime2, please wait...")
            #i_absAverT_arr = iabs #calcAverageArrayTime2(iabs)
        ## - - -                 
        ColorPrintY("Leaving CalcPhotCurrForAllSocsSimple2.") 
        #return AllPlots
        return tIntern1a, AllPlots, i_abs #AverT_arr
# - - - - - - - - - - - - - - - - - - - - -
def MakeLinSpaceAll (x1, x2, x3, x4, n1, n2, n3):
    omegas1=np.linspace(start=x1, stop=x2, num=n1,retstep=False)
    omegas2=np.linspace(start=x2, stop=x3, num=n2,retstep=False)
    omegas2 = omegas2[1:]
    omegas3=np.linspace(start=x3, stop=x4, num=n3,retstep=False)
    omegas3 = omegas3[1:]
    omegas1 = np.array(omegas1)
    omegas2 = np.array(omegas2)
    omegas3 = np.array(omegas3)
    omegas = np.concatenate((omegas1,omegas2,omegas3))
    return omegas
# - - - - - - - ColorLines- - - - - - - - - - - - -
def ColorLines(xx,yy1,x0,x1,m, info):
    clr = list(mcolors.TABLEAU_COLORS)
    yU, yL, yM = SplitPlotX3(xx,yy1, x0, x1)
    plt.plot(xx, yL, '-o', color=clr[m], label=info)    
    plt.plot(xx, yM, 'o', color=clr[m])
    plt.plot(xx, yU, '-o', color=clr[m])            
    print(f"{info}: std1={np.std(yL):.3g}, std2={np.std(yM):.3g},std3={np.std(yU):.3g}, ")                         

# - - - - - - - SplitPlot2- - - - - - - - - - - - -
def SplitPlot2(x,y,x01,x02):  
            # https://stackoverflow.com/questions/16343752/numpy-where-function-multiple-conditions          
            b1 = np.where(x<x01) 
            #b2 = np.where(x01<=x<x02) 
            b2 = np.where((x01<=x) & (x<x02)) # Ok
            '''
            Since there are no brackets here, the bitwise operator(&) is getting confused 
            here that what are you even asking it to get logical AND of, because in the operator 
            precedence table if you see, & is given precedence over < or > operators. 
            Here's the table from from lowest precedence to highest precedence.
            '''
            b3 = np.where(x02<=x) 
            
            x1=x[b1]
            y1=y[:len(x1)]
            maxY1 = np.max(y1)

            x2= x[b2] #x[b2]
            #x2 = x[(np.where((x01<=x) & (x<x02)))] #OK
            y2=y[:len(x2)]

            maxY2 = np.max(y2)

            x3=x[b3]
            y3=y[:len(x3)]
            maxY3 = np.max(y3)

            # y1 = y1/maxY1*maxY2
            # y2 = y2/maxY2*maxY2
            # y3 = y3/maxY3*maxY2

            # y1 = y1/maxY2
            # y2 = y2/maxY2
            # y3 = y3/maxY2
            
            return x1, y1, x2, y2, x3, y3
# - - - - - - - SplitPlotX3- - - - - - - - - - - - -
def SplitPlotX3(x,y, x0, x1):
    yUpper = np.ma.masked_where(x < x1, y)
    yLower = np.ma.masked_where(x > x0, y)
    yMiddle = np.ma.masked_where((x < x0) | (x > x1), y)
    return yUpper, yLower, yMiddle
# - - - - - - InsertPeriodicSocsInGrid- - - - - - - - - - - - - - - - -
def InsertPeriodicSocsInGrid(grid, isShowSocs=False, periodSoc=1e-15, spaceStep=1e-6, numCylsInX=7, numCylsInY=7, disp=7, gamMC=0.9):
    print("\nEntering InsertPeriodicSocsInGrid:\n")
    spaceStep = grid.grid_spacing
    print(f"{spaceStep=:.3e}")

    szGrid = grid.Nx,grid.Ny,grid.Nz
    szGridX = szGrid[0]*spaceStep
    szGridY = szGrid[1]*spaceStep
    szGridZ = szGrid[2]*spaceStep

    print(f"{szGridX=:.3e}, {szGridY=:.3e}, {szGridZ=:.3e}, objects={len(grid.objects)}")
    print(f"{szGridX=:.3e}, {szGridY=:.3e}, {szGridZ=:.3e}, sources={len(grid.sources)}")

    # if isShowSocs == True:
    #     print(f"\nSources={len(grid.sources)}")
    #     for ii in range(len(grid.sources)):
    #         ob = grid.sources[ii]             
    #         xyz = ob.x,ob.y,ob.z           
    #         print(f"[{ii}] --> {ob=},[{xyz[0]*spaceStep:.3e},{xyz[1]*spaceStep:.3e},{xyz[2]*spaceStep:.3e}]")

    print(f"\nObjects={len(grid.objects)}")
    qq_x = qq_y = 0
    pp_x = pp_y = 0
    resX = resY = 0
    socsNodes = []
    n7 = numCylsInX
    #arrNodes = np.zeros((n7,n7),dtype=int)
    arrNodesX = np.zeros(n7,dtype=int)
    arrNodesY = np.zeros(n7,dtype=int)
    #disp = 7
    for ii in range(len(grid.objects)):
        ob = grid.objects[ii] 
        nn = ob.Nx,ob.Ny,ob.Nz
        #xyz = ob.x,ob.y,ob.z
        gridObX = ob.x.start, ob.x.stop, ob.x.step
        gridObY = ob.y.start, ob.y.stop, ob.y.step
        gridObZ = ob.z.start, ob.z.stop, ob.z.step 
        print(f"[{ii}] --> {ob=},{nn=},{gridObX=},{gridObY=},{gridObZ=}")  
        
        qq_x = ob.x.start
        qq_y = ob.x.start    

        if ii > 0:            
            resX = int(0.5*(pp_x+qq_x + disp)) #, disp=int(self._iStepC/2))            
            resY = int(0.5*(pp_y+qq_y + disp))
            socsNodes.append((resX,resY)) 
            ddm = divmod(ii,n7)
        
            arrNodesX[ddm[0]]= resX
            arrNodesY[ddm[1]]= resY

        pp_x = ob.x.stop 
        pp_y = ob.y.stop      
        tmp=0    

    if 1: #OK?
        arrNodesX = spaceStep * arrNodesX 
        arrNodesY = spaceStep * arrNodesY 

    NSocsOutCyls = 0    
    #gamMC = 0.85
    for i1 in range(0,n7-1):
        for j1 in range(0,n7-1): 
            xr = np.random.random()
            # grid[arrNodesX[i1], arrNodesY[j1], 0] = fdtd.PointSource(
            #         period=periodSoc,
            #         name=f"pntsoc{str(arrNodesX[i1])}{str(arrNodesY[j1])}{"perXY"}->{str(i1)}",
            #     )
            #if 1: #xr>0.5: #debug MC
            if 1: #xr < gamMC: #MC
                grid[arrNodesX[i1], arrNodesX[j1], 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(arrNodesX[i1])}{str(arrNodesX[j1])}{'perXY'}->{str(i1)}",
                )
                NSocsOutCyls += 1

    print("\nLeaving InsertPeriodicSocsInGrid.\n")   
    return (grid, NSocsOutCyls, arrNodesX, arrNodesY) #, NSocsOutCyls 

# - - - - - - CalcTspSoc_all- - - - - - - - - - - - - - - - -
def  CalcTspSoc_all(sources, nPointSocs):      
#                 np.random.seed(1)
                 stp=1
            #      startTime = datetime.now()
            #      startTime2 = time.time() 
                        
            #      print(f"Start TSP 3D: {temperInit=}")
                #  nPenalObj =1
                #  xPenal0 = [i*stp for i in range(1,nPenalObj)]
                #  yPenal0 = [i*stp for i in range(1,nPenalObj)]  
                 xPenal0, yPenal0, zPenal0 =[],[],[]
                 xRandEmittList, yRandEmittList = np.zeros(nPointSocs),np.zeros(nPointSocs)
                 zRandEmittList = np.zeros(nPointSocs)
                 if 1:                       
                        print(f"\nSources={len(sources)}")
                        for ii in range(len(sources)):
                                    ob = sources[ii]             
                                    xyz = ob.x,ob.y,ob.z      
                                    xRandEmittList[ii], yRandEmittList[ii] =  xyz[0],xyz[1]   
                                    zRandEmittList[ii] =  xyz[2]
                                    #print(f"[{ii}] --> {ob=},[{xyz[0]*spaceStep:.3e},{xyz[1]*spaceStep:.3e},{xyz[2]*spaceStep:.3e}]")
                 
                 #pathFin3D = 0.0   
                 isCase3D = xyz[2]>0                       
                 iorder = list(range((nPointSocs)+0))
                 nCITY1 = (nPointSocs) 

                 #{"NCITY": "40", "isTSP3D": "True", "seed": "2", "isSphere": "True", "isMayavi": "False", "hCyl": "0.8", "temperInit": "1e-1", "penalTsp": "-0.1", "alphaSphs": "0.7", "alphaCyls": "0.8", "alphaAtoms": "1", "nColor": "20", "key": "1x1", "isShowLinkLines": "False", "radSph": "0.3", "radAtm": "11", "isShwIntn": "True", "dim": "2", "ampNoise": "0.0", "isCassini": "False"}
                 penalTsp = 0                  
                 nr_Tsp = NR_Tsp(nCITY1, penal0 = penalTsp, seed=1, x0PenaltyList=xPenal0, y0PenaltyList = yPenal0, z0PenaltyList = zPenal0
                                 , r0PenaltyList=1, temperInit = 0.1, isSphere = True, hCyl = 0.8) #, ampNoise = 0.1  )
                 if isCase3D == True:
                    pathFin3D = -1.0
                    pathFin3D = nr_Tsp.anneal3D_acyncio(xRandEmittList, yRandEmittList, zRandEmittList, iorder) #, seed=seed, penal0=penal0)   
                    if pathFin3D != None: 
                        print(pathFin3D)
                        ColorPrintG(f"Final path: {pathFin3D=:.3}") 
                 else: #2D  
                    pathFin2D = nr_Tsp.anneal2D_acyncio(xRandEmittList, yRandEmittList, iorder) #, seed=seed, penal0=penal0)    
                    if pathFin2D != None:
                        ColorPrintG(f"Final path: {pathFin2D=:.3}")    

            # endTime = datetime.now()
            # endTime2 = time.time() 

            # td = (endTime - startTime).total_seconds()
            # print(f"The time of execution of program is : {td:.2} sec.")

            # strTime =  timerBgn(startTime2, endTime2)
            # ColorPrintY(f"\nTime of execution = {strTime}\n")  

#region TSP plotting
                 if 1:
                        xPlot = np.zeros([nCITY1+1])
                        yPlot = np.zeros([nCITY1+1])
                        if isCase3D == True:
                            zPlot = np.zeros([nCITY1+1])
                        else:
                            zPlot = None
                        
                        for _ in range(nCITY1):                                        
                            for j in range(nCITY1):
                                    k = iorder[j]
                                    xPlot[j] = xRandEmittList[k] 
                                    yPlot[j] = yRandEmittList[k] 
                                    if isCase3D == True:
                                                zPlot[j] = zRandEmittList[k] 

                        xPlot[nCITY1 - 0] = xPlot[0]
                        yPlot[nCITY1 - 0] = yPlot[0]
                        if isCase3D == True:
                            zPlot[nCITY1 - 0] = zPlot[0]

            # end_time = datetime.now()
            # print(f'Duration: {end_time - start_time}')

            # if dim == 3:
            #     print("Plotting 3D...")

            #     fig = plt.figure()
            #     ax = fig.add_subplot(projection='3d')
            #     r = rr0
#endregion            
                 return xPlot,yPlot,zPlot
# - - - - - - GridInfo- - - - - - - - - - - - - - - - -
def GridInfo(grid, isShowSocs=False):
    print("\nEntering GridInfo:\n")
    spaceStep = grid.grid_spacing
    print(f"{spaceStep=:.3e}")

    szGrid = grid.Nx,grid.Ny,grid.Nz
    szGridX = szGrid[0]*spaceStep
    szGridY = szGrid[1]*spaceStep
    szGridZ = szGrid[2]*spaceStep

    print(f"{szGridX=:.3e}, {szGridY=:.3e}, {szGridZ=:.3e}, objects={len(grid.objects)}")
    print(f"{szGridX=:.3e}, {szGridY=:.3e}, {szGridZ=:.3e}, sources={len(grid.sources)}")

    if isShowSocs == True:
        print(f"\nSources={len(grid.sources)}")
        for ii in range(len(grid.sources)):
            ob = grid.sources[ii]             
            xyz = ob.x,ob.y,ob.z           
            print(f"[{ii}] --> {ob=},[{xyz[0]*spaceStep:.3e},{xyz[1]*spaceStep:.3e},{xyz[2]*spaceStep:.3e}]")

    print(f"\nObjects={len(grid.objects)}")
    for ii in range(len(grid.objects)):
        ob = grid.objects[ii] 
        nn = ob.Nx,ob.Ny,ob.Nz
        xyz = ob.x,ob.y,ob.z
        gridObX = ob.x.start, ob.x.stop, ob.x.step
        gridObY = ob.y.start, ob.y.stop, ob.y.step
        gridObZ = ob.z.start, ob.z.stop, ob.z.step        
        
        print(f"[{ii}] --> {ob=},{nn=},{gridObX=},{gridObY=},{gridObZ=}")       
    
        szX0, szX1 = np.array(ob.x.start)*spaceStep, np.array(ob.x.stop)*spaceStep        
        szX2 = (1.0 if ob.x.step==None else ob.x.step) * spaceStep        

        szY0, szY1 = np.array(ob.y.start)*spaceStep, np.array(ob.y.stop)*spaceStep
        szY2 = (1.0 if ob.y.step==None else ob.y.step) * spaceStep

        szZ0, szZ1 = np.array(ob.z.start)*spaceStep, np.array(ob.z.stop)*spaceStep
        szZ2 = (1.0 if ob.z.step==None else ob.z.step) * spaceStep
        
        szX, szY, szZ =szX1-szX0, szY1-szY0, szZ1-szZ0
        print(f"\tPos X: from= {szX0:.3e}, to= {szX1:.3e}, size={szX:.3e}")
        print(f"\tPos Y: from= {szY0:.3e}, to= {szY1:.3e}, size={szY:.3e}")
        print(f"\tPos Z: from= {szZ0:.3e}, to= {szZ1:.3e}, size={szZ:.3e}\n")
    
    print("\nLeaving GridInfo.\n")    
# - - - - - - - CalcArrWithDetails- - - - - - - - - - - - - - - - - - -
def CalcArrWithDetails(x,y0,f, nDetail=10, par=1, regPlaneSoc=0):
            ColorPrintC("Entering CalcArrWithDetails:")
            y=np.array(y0)
            y=y[:,0]
            df = np.gradient(y,x)
            #n100 = len(x)
            nSh=1
            c = [(x[i-nSh], x[i+nSh]) for i in range(nSh,len(x)-nSh) if df[i]==df.max()]
            
            # if regPlaneSoc == 2 or regPlaneSoc == 0:
            #      c = [(x[i-nSh], x[i+nSh]) for i in range(len(x)) if df[i]==df.max()]
            # else:
            #      c = [(x[i-nSh], x[i+nSh]) for i in range(len(x)) if y[i]==y.max()]
                             
            c = np.array(c)
            c = c.flatten()

            #print(f"{c=},{np.shape(c)=}")

            # plt.plot(x,y, '-o',label='y(x)')
            # #plt.plot(x,df, '-*', label='df')
            # plt.legend()
            # plt.grid()
            # plt.xscale('log')
            # plt.show()
            
            xInit, xFin = c[0], c[1]
            xInit, xFin = xInit*0.7, xFin*1.3

            xInit = xInit if xInit>x[0] else x[0]
            xFin = xFin if xFin<x[-1] else x[-1]
            
            print(f"{xInit=:.2e}, {xFin=:.2e}")
            n100 = 14
            xNew= np.linspace(xInit, xFin, n100*1)
            xNew = np.array(xNew)
            xNew = xNew.flatten()

            yNew = f(xNew,par)
            yNew = np.array(yNew)

            yNew0=yNew[:,0]
            # plt.plot(xNew, yNew, '-o', label='f(xNew)')
            # # plt.plot(x, df, '-o', label='df/dx')
            # plt.legend()
            # plt.grid(True)
            # plt.xscale('log')
            # plt.show()

            xAll = np.concatenate((x,xNew))
            yAll = np.concatenate((y,yNew0))

#https://www.geeksforgeeks.org/python-integrity-sorting-in-two-lists/
            sorted_indices = np.argsort(xAll)
            xAll = xAll[sorted_indices]
            yAll = yAll[sorted_indices]
            ColorPrintC("Leaving CalcArrWithDetails.")
            return xAll,yAll
#  - - - - - - - - - - - - -
def Cylinder(rad, x,y,h, n100=100):
    center = (x, y)        
    angulo = np.linspace(0, 2*np.pi, n100)
    xcom = np.sin(angulo) * rad + center[0]
    ycom = np.cos(angulo) * rad + center[1]    
    # Altura del cilindro
    z = np.linspace(0, h, n100)    
    return xcom, ycom, z
#  - - - - - - - - - - - - -
    #def DisplayArrCylinder(self    ): #diamCyl,hCyl,_numCylsInX, _sizeBgn
def DisplayArrCylinder(diamCyl, hCyl, numCylsInX, sizeBgn, color0="Random"):
            print("Entering DisplayArrCylinder, please wait...")
            cmap = plt.get_cmap('rainbow')
            fig = plt.figure()
            ax = fig.add_subplot(111, projection='3d')
            np.random.seed(5)
            #diamCyl = self._diamExt
            # nz = self._sizeNz
            
            #hCyl = int(self._hCyl)  # OK
            h = hCyl
            #h = self._hz
            #h = np.random.rand(1,2) * 10
            #ni, nj = 5-2, 5 
            n6 = numCylsInX
            # ni, nj = self._sizeBgn, self._sizeBgn 
            ni, nj = n6, n6

            sz = sizeBgn
            rad = diamCyl/2 
            #rad = sz/21
            stpI = sz/ (ni+1)
            stpJ = sz/ (nj+1)

            for i in range(ni):    
                for j in range(nj):    
                    if color0 == "Random":   
                        color = np.random.rand(3+0,)
                    else:    
                        color = color0
                    x, y = stpI*i, stpJ*j                    
                    x0, y0, z0 = Cylinder(rad, x,y,h)
                    X, Z = np.meshgrid(x0, z0)
                    Y, _ = np.meshgrid(y0, z0)
                    #color = "Blue"
                    ax.plot_surface(X, Y, Z,  color=color)

            ax.set_xlabel('X')
            ax.set_ylabel('Y')
            ax.set_zlabel('Z')
            ax.set_title(f'Periodic cylinders, {h=}, {ni=}, {nj=}, {sz=}, {rad=:.3}')

            print("Done. Leaving DisplayArrCylinder.")
            plt.show()
            
#  - - - - - - - - - - - - -
def Plot_2x1(t1, f1, inf1, t2, f2, inf2, t3, f3, inf3):
    plt.figure()
    #axs = gs.subplots(sharex=True, sharey=True)
    plt.subplot(211)
    #plt.title(inf1)
    #plt.xticks([])
    plt.grid(True)
    plt.plot(t1, f1, '-k', label = inf1)
    plt.legend()

    plt.subplot(212)
    #plt.title(inf2)
    plt.grid(True)
    plt.plot(t2, f2, '-r', label = inf2)
    plt.plot(t3, f3, '-b', label = inf3)
    plt.legend()
    plt.xlabel("time")
    #plt.xticks([])

    # plt.subplot(313)
    # #plt.title(inf3)
    # plt.grid(True)
    # plt.plot(t3, f3, '-b', label = inf3)
    # plt.legend()

    # # Hide x labels and tick labels for all but bottom plot.
    # # for ax in axs:
    # #     ax.label_outer()
    # #plt.xticks([])

    plt.tight_layout()

    plt.show()

# - - - - - - - - - Plot_3x1- - - - - - - - - - - - - -
def Plot_3x1(t1, f1a, inf1a, f1b, inf1b, t2, f2, inf2, t3, f3, inf3, t4, f4, inf4, infoBott):
    plt.figure()
    #axs = gs.subplots(sharex=True, sharey=True)
    plt.subplot(311)
    #plt.title(inf1)
    #plt.xticks([])
    plt.grid(True)
    plt.plot(t1, f1a, label = inf1a)
    plt.plot(t1, f1b, label = inf1b)
    plt.legend()

    plt.subplot(312)
    #plt.title(inf2)
    plt.grid(True)
    plt.plot(t2, f2, '-r', label = inf2)
    plt.legend()
    #plt.xticks([])

    plt.subplot(313)
    #plt.title(inf3)
    plt.grid(True)
    plt.plot(t3, f3,  label = inf3)
    plt.plot(t4, f4,  label = inf4)
    plt.legend()
    plt.xlabel(infoBott)

    # plt.subplot(414)
    # #plt.title(inf3)
    # plt.grid(True)
    # plt.plot(t3, f3, '-b', label = inf3)
    # plt.legend()

    # Hide x labels and tick labels for all but bottom plot.
    # for ax in axs:
    #     ax.label_outer()
    #plt.xticks([])

    plt.tight_layout()

    #plt.show()    

# - - - - - - - - - - - - - - - - - - - - - - -
def Plot_ff31(t1, f1, inf1, t2, f2, inf2, t3, f3, inf3):
    plt.figure()
    #axs = gs.subplots(sharex=True, sharey=True)
    plt.subplot(311)
    #plt.title(inf1)
    #plt.xticks([])
    plt.grid(True)
    plt.plot(t1, f1, '-k', label = inf1)
    plt.legend()

    plt.subplot(312)
    #plt.title(inf2)
    plt.grid(True)
    plt.plot(t2, f2, '-r', label = inf2)
    plt.legend()
    #plt.xticks([])

    plt.subplot(313)
    #plt.title(inf3)
    plt.grid(True)
    plt.plot(t3, f3, '-b', label = inf3)
    plt.legend()
    plt.xlabel("t [time]")
    # Hide x labels and tick labels for all but bottom plot.
    # for ax in axs:
    #     ax.label_outer()
    #plt.xticks([])

    plt.tight_layout()

    plt.show()  
# - - - - - - - - - - - - - - - 
def extractBetween(strInit, s1, s2):
    #https://thispointer.com/extract-substring-between-two-markers-in-python/
    before, mk1, after = strInit.partition(s1)
    subStr, mk2, after = after.partition(s2)
    return subStr
# - - - - - - - - - - - - - - - 
def substring(strInit, s1,s2):   
    return  extractBetween(strInit, s1, s2)
# - - - - - - - - - - - - - - - 
def substring0(s, start, end): #?
    # https://stackoverflow.com/questions/663171/how-do-i-get-a-substring-of-a-string-in-python
    """Remove `start` characters from the beginning and `end` 
    characters from the end of string `s`.

    Examples
    --------
    >>> substring('abcde', 0, 3)
    'abc'
    >>> substring('abcde', 1, None)
    'bcde'
    """
    return s[start:end]
# - - - - - - - - - - - - - - - 
async def task_coroutine2(Func,w):        
        #res = mainClass_3D.SimpleCalcJqp(w)        
        res = Func(w)        
        print(f'\t -->>> executing the task {w=:.3e} ') 
        return res       
        #await asyncio.sleep(1)
# - - - - - - - - - - - - - - - 
async def mainAsync(func,omegas):    
        print('\t ---> main coroutine started')                
        tasks = [asyncio.create_task(task_coroutine2(func,omegas[i])) 
                     for i in range(len(omegas))]                        
        pp=[]
        for task in tasks:
            pp.append(await asyncio.gather(task))
                
        #print('Done mainAsync.')
        return pp            
# - - - - - - - - - - - - - - -
def matchesInSourcesOld(listOfSocs, info):   
        return [x for x in listOfSocs if info in x.name]
# - - - - - - - - - - - - - - -
def mutchesSocList(listOfSocs, typeToCheck):   
        return [x for x in listOfSocs if type(x) is typeToCheck]
# - - - - - - - - - - - - - - -
def removePlaneSocsFromList(listOfSocs, typeToRemove): #, info="PlaneSource"):       
        return [x for x in listOfSocs if type(x) != typeToRemove]
# - - - - - - - - - - - - - - -
def addPlaneSocXY(grid, xPlaneMin, xPlaneMax, periodSoc=1, amplitude=1, pmlSize = 0):
    polarField = "y"
    xPlaneSlice = slice(xPlaneMin, xPlaneMax)
    #pmlSize = 
   # https://stackoverflow.com/questions/9755538/how-do-i-create-a-list-of-random-numbers-without-duplicates
    rnd = random.sample(range(100000), 1000)       
    #grid[xPlaneSlice, pmlSize : -pmlSize , pmlSize : -pmlSize ] = fdtd.PlaneSource(
    grid[xPlaneSlice, 10:100 , 10:100  ] = fdtd.PlaneSource(
            period=periodSoc, name=str(rnd), amplitude = amplitude, polarization = polarField)
    # grid[xPlaneSlice, pmlSize : , pmlSize :  ] = fdtd.PlaneSource(
    #         period=periodSoc, name=str(rnd), amplitude = 0, polarization = polarField)
# - - - - - - - - - - - - - - -
def addPlaneSocZY(grid, zPlaneMin, zPlaneMax, periodSoc=1, amplitude=1, pmlSize = 0):
    polarField = "y"
    zPlaneSlice = slice(zPlaneMin, zPlaneMax)
   # https://stackoverflow.com/questions/9755538/how-do-i-create-a-list-of-random-numbers-without-duplicates
    rnd = random.sample(range(100000), 1000)       
    #grid[pmlSize :-pmlSize ,pmlSize :-pmlSize ,zPlaneSlice] = fdtd.PlaneSource(
    grid[10:100 , 10:100 ,zPlaneSlice] = fdtd.PlaneSource(
            period=periodSoc, name=str(rnd), amplitude = amplitude, polarization = polarField)
# - - - - - - - - - - - - - - -
def IsPlaneSoc(nameSoc):
    return nameSoc == "planeSoc"
# - - - - - - - - - - - - - - -
def IsTypeOfSoc(x, typeSoc):
        return type(x) == typeSoc
# - - - - - timerBgn- - - - - - - - - - - - - - - - - - - - - - - -
def timerBgn(start, end):
        hours, rem = divmod(end - start, 3600)
        minutes, seconds = divmod(rem, 60)
        return "{:0>2}:{:0>2}:{:05.2f}".format(int(hours), int(minutes), seconds)
#  - - - - - - - CalcCriticPlot- - - - - - - - - - - - -
def CalcCriticPlot(wc, h, n50):
    print("Entering CalcCriticPlot:")
    omegasList = []
    resList = []

    wc = 2.5e12
    # $h = 0.3
    h = 0.2
    n50 = 18 - 0
    for i in np.arange(2, n50 - 0, h):
        w = np.exp((1 * i + 20) * 1.0e-0)
        omegasList.append(w)
        # resArray[i] = 1/np.cosh(omegasArray[i]-8)
        resList.append(1 / (1 + (wc / w) ** 2))
    omegasArray = np.array(omegasList)  # *1e-6
    resArray = np.array(resList)
    print("Leaving CalcCriticPlot.\n")
    return omegasArray, resArray
#  - - - - - - - fit_func- - - - - - - - - - - - -
def fit_func(x, a, b):
        return a * (np.tanh(x - b) + 1)
#  - - - - - - - CalcFitting- - - - - - - - - - - - -
def CalcFitting(x, y, info, guess):
    print("- - - - - - - - - -\nEntering CalcFitting:")
    a1, b1 = guess[0], guess[1]  # 0.1, 20 #*THz1Inv
    param, param_cov = curve_fit(fit_func, x, y, p0=(a1, b1))
    print(f"Found: {param=}")
    # print(f'{param_cov=}')
    perr = np.sqrt(np.diag(param_cov))
    print("perr=", perr)
    [a1, b1] = param
    print("Leaving CalcFitting\n----------------\n")
    return [a1, b1, perr]
#  - - - - - - - isPointSource- - - - - - - - - - - - -
def isPointSource(grid, i):
        return type(grid.sources[i]) is fdtd.sources.PointSource
# - - - - - - - - - - - - - - Calc_JqpInSingleCnt_vs_Time- - - - - - - - - - - - - - - - - -
def Calc_JqpInSingleCnt_vs_Time(
    gridLoc, JqpInSingleCnt_List, JqpInSingleCntAver_List, timeCurrent, nmbCnt
):  # , tMax, nPoints, gamma, listField3D):
    currentRes = 0
    objCount = len(gridLoc.objects)
    # for nn in  range(objCount):
    if 1:
        getThisObj = gridLoc.objects[nmbCnt]  # get CNT number=nmbCnt
        currInSingleCnt = (
            getThisObj._DrudeObject1__jqp
        )  # get el.current in this Cnt [100,100,100]
        currentRes = np.sum(
            np.abs(currInSingleCnt)
        )  # sum over all spatial length h for Cnt
        # currentRes = (np.abs(currInSingleCnt))
        # currentRes = (np.abs(currInSingleCnt))
    JqpInSingleCnt_List.append(currentRes)
    JqpInSingleCntAver_List.append(
        calcAverage(JqpInSingleCnt_List, timeCurrent * 1)
    )  # JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01))
# - - - - - - - - - - - - - - Calc_JqpTotal_vs_Time- - - - - - - - - - - - - - - - - -
def Calc_JqpTotal_vs_Time(
    gridLoc, JqpTotal_List, JqpTotalAver_List, timeCurrent
):  # change JqpTotal_List, JqpTotalAver_List
    currentTot = 0
    objCount = len(gridLoc.objects)
    for nn in range(objCount):
        getThisObj = gridLoc.objects[nn]
        currInSingleCnt = getThisObj._DrudeObject1__jqp
        # currentTot += np.sum(np.abs(currInSingleCnt))
        currentTot += np.max(np.abs(currInSingleCnt))
    JqpTotal_List.append(currentTot)
    JqpTotalAver_List.append(
        calcAverage(JqpTotal_List, timeCurrent * 1)
    )  # JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01))
# - - - - - - - - - - - - - - Calc_JqpTotalAverH_vs_TimeSimple- - - - - - - - - - - - - - - - - -
def Calc_JqpTotalAverH_vs_TimeSimple(
    gridLoc, JqpTotal_List, JqpTotalAver_List, timeCurrent
):  # change back JqpTotal_List, JqpTotalAver_List
        currentTot = 0  # H is the hight of Cnt
        nSize = gridLoc.Nz
        objCount = len(gridLoc.objects)
        for nn in range(objCount):
            getThisObj = gridLoc.objects[nn]
            currInSingleCnt = getThisObj._DrudeObject1__jqp
            # currentTot += np.sum(np.abs(currInSingleCnt)) # sum over all spatial length h for Cnt
            # currentTot = np.sum(np.abs(currInSingleCnt)) / nSize # average over all spatial length (Nz) h for Cnt
            currentTot = LA.norm(currInSingleCnt) / nSize  # OK
            # currentTot = LA.norm(currInSingleCnt**2)/ nSize #debug
            # currentTot = np.sum((currInSingleCnt)) # sum over all spatial length h for Cnt
            # currentTot += np.max(np.abs(currInSingleCnt))

        JqpTotal_List.append(currentTot) # only for last CNT?
        JqpTotalAver_List.append(
            calcAverage(JqpTotal_List, timeCurrent * 1)
        )  # JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01))

        currentTot0 = JqpTotal_List[-1] # give last element
        currentTotAver0 = JqpTotalAver_List[-1] # give last element
        
        return [currentTot0, currentTotAver0]
# - - - - - - - - - - - - - - Calc_JqpTotalAverH_vs_Time_Advan- - - - - - - - - - - - - - - - - -
def Calc_JqpTotalAverH_vs_Time_Advan(
    gridLoc, JqpTotal_List, JqpTotalAver_List, timeCurrent #, JqpTotalXYZ_List=None
):  # change back JqpTotal_List, JqpTotalAver_List
        currentTot = 0  # H is the hight of Cnt
        nSize = gridLoc.Nz
        objCount = len(gridLoc.objects) # get a number of all objects
        #if (JqpTotalXYZ_List==None):
        JqpTotalXYZ_List = []
        for nn in range(objCount):
            getThisObj = gridLoc.objects[nn] # get an objects [nn]
            typeThisObj = type(getThisObj)
            
            isCNT = "DrudeObject1.cyl" in getThisObj.name # is CNT?
            if isCNT == True: 
                #!! In this array of CNT some elements (not belonging to the wall of CNT) may be empty!? 
                rr = extractBetween(getThisObj.name,"[","]") #extract x,y coord.from name                
                xx = rr.split(',')
                xC,yC = int(xx[0]),int(xx[1]) # x,y position of CNT
                        
                currInAllCnt = getThisObj._DrudeObject1__jqp # get el.current in all X,Y CNTs
                currInSingleCnt_xy = currInAllCnt[xC,yC] # get el.current in this  x,y CNT              
                
                currentTot = LA.norm(currInAllCnt) / nSize  # OK, calc. average el.current in all CNT
                
                JqpTotal_List.append(currentTot) #add to list of all CNT. debug in the loop
                
                if 0: # it will be used in future to see 2D-map of all ring-cnt currents, if there is any similarity to percol?
                    JqpTotalXYZ_List.append([xC,yC,currentTot])

        #JqpTotal_List.append(currentTot) #OK off the loop
        JqpTotalAver_List.append(
            calcAverage(JqpTotal_List, timeCurrent * 1)) #Calc.average for ALL the CNT-currents in the system at fixed wP                

        currentTot0 = JqpTotal_List[-1] # why use only last ? ==> currentTot0 must not be used since it belongs only last CNT!
        currentTotAver0 = JqpTotalAver_List[-1] # contains the average current of ALL the rings in 2D!
        
        return [currentTot0, currentTotAver0]
# - - - - - - - - - - - - - - Calc_JqpInCNT_vs_Wp- - - - - - - - - - - - - - - - - -
def Calc_JqpInCNT_vs_WpTmp(
    gridLoc,
    nmbCntShow_jmp,
    JmpMax_List,
    JmpMaxAver_List,
    JmpMin_List,
    JmpMinAver_List,
    omegaP,
):  # , tMax, nPoints, gamma, listField3D):
    # n = len(gridLoc.objects)
    # wrong, under constraction!!

    objCount = len(gridLoc.objects)
    for nn in range(objCount):
        getThisObj = gridLoc.objects[nn]
        currInSingleCnt = getThisObj._DrudeObject1__jqp
        max_jqp = np.amax(currInSingleCnt)
        min_jqp = np.amin(currInSingleCnt)
        currentTot += currentTot
    # print(f'No CNT where max value __jqp is shown {nmb0=}')
    """
        getThisObj = gridLoc.objects[nmbCntShow_jmp]                            
        singleCnt = getThisObj._DrudeObject1__jqp
        singleCntCenter = getThisObj._DrudeObject1__jqp[int(n/2)]                            

        max_jqp = np.amax(singleCnt); min_jqp = np.amin(singleCnt)
        if 0:
            if max_jqp > 100:
                getThisObj.x
                getThisObj.Nx
                # vol_3D = singleCnt[getThisObj.x, getThisObj.y, getThisObj.z] #OK
                vol_3D = singleCnt[getThisObj.x, getThisObj.y, getThisObj.z, 0]
                vol_2D = singleCntCenter[getThisObj.x,getThisObj.y] #,snglCnt.z]
                # volPlot_2D = vol_2D[:,:,2]
                # volPlot_2D = vol_3D[:,:,int(snglCnt.Nz/2)]
                # volPlot_2D = vol_3D[:,:,20,0]
                # Plot3D_1(volPlot_2D)
                ScrollArray3D (vol_3D, 'info', False, 'fName')
                tmpNmb = 1
        JmpMax_List.append(max_jqp)        
        JmpMaxAver_List.append(calcAverage(JmpMax_List, timeCurrent*1)) #JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01)) 
        JmpMin_List.append(min_jqp)        
        JmpMinAver_List.append(calcAverage(JmpMin_List, timeCurrent*1)) #JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01)) 
        """
# - - - - - - - - - - - - - - Calc_JqpInCNT_vs_T- - - - - - - - - - - - - - - - - -
def Calc_JqpInCNT_vs_T(
    gridLoc,
    nmbCntShow_jmp,
    JmpMax_List,
    JmpMaxAver_List,
    JmpMin_List,
    JmpMinAver_List,
    timeCurrent,
):  # , tMax, nPoints, gamma, listField3D):
    n = len(gridLoc.objects)
    # print(f'No CNT where max value __jqp is shown {nmb0=}')
    getThisObj = gridLoc.objects[nmbCntShow_jmp]
    singleCnt = getThisObj._DrudeObject1__jqp
    singleCntCenter = getThisObj._DrudeObject1__jqp[n // 2]

    max_jqp = np.amax(singleCnt)
    min_jqp = np.amin(singleCnt)
    JmpMax_List.append(max_jqp)
    JmpMaxAver_List.append(
        calcAverage(JmpMax_List, timeCurrent * 1)
    )  # JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01))
    JmpMin_List.append(min_jqp)
    JmpMinAver_List.append(
        calcAverage(JmpMin_List, timeCurrent * 1)
    )  # JmpMaxAver_List.append(calcAverage(JmpMax_List,timeCurrent*0.01))
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
def calcAverage0(lst, time):
        return sum(lst) / time if time > 0 else 1
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
def calcAverage(lst, time):
        return np.sum(np.array(lst)) / time if time > 0 else 1
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
def calcAverageArrayTime2Old(lst):
        n=len(lst)
        arrAverT = np.zeros(n)
        lst1 = []        
        for i in range(0,n):
            lst1.append(lst[i])  
            arrAverT[i] += np.median(lst1) 
        #return np.sqrt(arrAverT)
        return(arrAverT)
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
def calcAverageArrayTime2(lst): #new
        # https://www.geeksforgeeks.org/python-cloning-copying-list/
        n=len(lst)
        arrAverT = np.zeros(n)       

        for i in range(1,n):
            li_copy = lst[slice(i)]            
            arrAverT[i] += np.median(li_copy) 
        
        return(arrAverT)
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
def Plot3D_1(data2D, info="Plot3D_1 info", hasShowNow=True, xlabel="x", ylabel="y", view0=[90,-90]):
    xx = list(range(np.shape(data2D)[0]))
    yy = list(range(np.shape(data2D)[1]))

    X, Y = np.meshgrid(xx, yy)
    Z = data2D[X, Y]

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")
    # https://www.geeksforgeeks.org/how-to-change-angle-of-3d-plot-in-python/
    # ax.plot3D(x, y, z, 'green')
    # ax.view_init(120, 30)
    # ax.plot_wireframe(X, Y, Z, rstride=2, cstride=0, cmap='jet')
    surf = ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap="jet")
    # ax.set_xlabel('x'); ax.set_ylabel('t')
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.view_init(view0[0], view0[1])
    ax.set_title(info, fontsize=11) #OK
    # Add a color bar which maps values to colors.
    # fig.colorbar(surf, shrink=0.5, aspect=5)
    fig.colorbar(surf, shrink=0.5, aspect=13)
    plt.tight_layout()
    plt.grid()
    if hasShowNow == True:
        plt.show()
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
def Plot3D(xx, yy, data2D, info):
    X, Y = np.meshgrid(xx, yy)
    Z = data2D[X, Y]

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")

    # ax.plot_wireframe(X, Y, Z, rstride=2, cstride=0, cmap='jet')
    ax.plot_surface(X, Y, Z, rstride=1, cstride=1, cmap="jet")
    # ax.set_xlabel('x'); ax.set_ylabel('t')
    ax.set_xlabel("t")
    ax.set_ylabel("x")
    ax.set_title(info, fontsize=10)
    plt.tight_layout()
    plt.show()
# - - - - - - - - - - - - - - - - - - - - - - -
def CreateStrToCSV1(EnerTotal1, pSymb, omegaP, ipr):
    # ener1 = EnerTotal1[:lengthOfTableIPR] # !!??short for debug !!!
    # ener1 = 1e18*EnerTotal1 # !!??short for debug !!!
    ener1 = 1e0 * EnerTotal1  # !!??short for debug !!!
    ez2 = list(ener1)  # np.around(ez1, decimals=3)
    ez2 = precision_round(ez2, digits=5)

    sTmp = json.dumps(ez2.tolist())
    tmp3 = [sTmp]
    tmp = int(ipr * 10000)

    tmp = pSymb + str(int(ipr * 10000))  # new
    # tmp = str(int(ipr*10000))

    toFile = [omegaP * 1e-40] + tmp3 + [tmp]  # wP in THz!
    # toFile = [omegaP*1e-40] + tmp3 + ["|"+str(tmp)+">"] # wP in THz!
    toFile = [omegaP * 1e-40] + tmp3 + [tmp]  # wP in THz!
    toFile = str(toFile)
    toFile = toFile.replace("[", "")
    toFile = toFile.replace("]", "")
    return toFile.replace("'", "")
# - - - - - - - - - - - - - - - - - - - - - - -
def CreateStrToCSV2(EnerTotal1, pSymb, omegaP, ipr):  # from _6w
        ener1 = EnerTotal1
        ez2 = list(ener1)
        tmp3 = [str(ez2)]
        tmp = int(ipr * 10000)
        toFile = [omegaP * 1e-40] + tmp3 + [(tmp)]  # wP in THz!
        toFile = str(toFile)
        toFile = toFile.replace("[", "")
        return toFile.replace("]", "")
# - - - - - - - - - - - - - - - - - - - - - - -
def CreateStrToCSV3(EnerTotal1, pSymb, omegaP, ipr):  # from _6x
        ener1 = EnerTotal1  # !!??short for debug !!!
        ez2 = list(ener1)  # np.around(ez1, decimals=3)
        tmp3 = [f"{np.around(ez2,decimals=0)}"]  # +[str(np.around(ipr,decimals=4))]
        tmp3 = [str(ez2)]

        tmp = pSymb + str(ipr * 10000)
        toFile = [omegaP * 1e-40] + tmp3 + [(tmp)]  # wP in THz!
        toFile = str(toFile)
        toFile = toFile.replace("[", "")
        toFile = toFile.replace("]", "")
        return toFile.replace("'", "")
# - - - - - - - - - - - - - - - - - - - - - - -
def CreateStrToCSV4(EnerTotal1, pSymb, omegaP, ipr):  # from _6y
        ener1 = EnerTotal1  # !!??short for debug !!!
        ez2 = list(ener1)  # np.around(ez1, decimals=3)
        ez2 = precision_round(ez2, digits=3)

        sTmp = json.dumps(ez2.tolist())
        tmp3 = [sTmp]
        tmp = int(ipr * 10000)
        tmp = pSymb + str(int(ipr * 10000))

        toFile = [omegaP * 1e-40] + tmp3 + [tmp]  # wP in THz!
        toFile = [omegaP * 1e-40] + tmp3 + [tmp]  # wP in THz!
        toFile = str(toFile)
        toFile = toFile.replace("[", "")
        toFile = toFile.replace("]", "")
        return toFile.replace("'", "")
# - - - - - - - - - - - - - - - - - - - - - - -
def CreateStrToCSV5(
    EnerTotal1, pSymb, omegaP, ipr
):  # from _6v, !! Here EnerTotal1 <---> mainClass_2D._ez
        ez = EnerTotal1  # mainClass_2D._ez
        ez1 = ez.flatten()
        ez2 = list(ez1)  # np.around(ez1, decimals=3)
        # tmp = [f'{omegaP:.3e}'] + [str(ez2)] +[str(np.around(ipr,decimals=4))]
        # tmp3 = [f'{np.around(ez2,decimals=4):.3e}'] #+[str(np.around(ipr,decimals=4))]
        tmp3 = [f"{np.around(ez2,decimals=0)}"]  # +[str(np.around(ipr,decimals=4))]
        # tmp3 = [f'{ez2:.3e}']
        tmp3 = [str(ez2)]
        # tmp = tmp3 +[str(np.around(ipr,decimals=4))]
        # tmp = [f'{omegaP*1e-40:.4e}'] + tmp3 + [str(np.around(ipr,decimals=3))] # wP in THz!
        tmp = int(ipr * 10000)
        return [f"{omegaP*1e-40:.4e}"] + tmp3 + [str(tmp)]
# - - - - - - - - - - - - - - - - - - - - - - -
def CreateStrToCSV6(EnerTotal1, pSymb, omegaP, ipr):  # from _6z
        ener1 = 1e0 * EnerTotal1  # !!??short for debug !!!
        ez2 = list(ener1)  # np.around(ez1, decimals=3)
        ez2 = precision_round(ez2, digits=5)

        sTmp = json.dumps(ez2.tolist())
        tmp3 = [sTmp]
        # tmp = int(ipr*10000)

        tmp = pSymb + str(int(ipr * 10000))  # new
        # tmp = str(int(ipr*10000))

        toFile = [omegaP * 1e-40] + tmp3 + [tmp]  # wP in THz!
        # toFile = [omegaP*1e-40] + tmp3 + ["|"+str(tmp)+">"] # wP in THz!
        toFile = [omegaP * 1e-40] + tmp3 + [tmp]  # wP in THz!
        toFile = str(toFile)
        toFile = toFile.replace("[", "")
        toFile = toFile.replace("]", "")
        return toFile.replace("'", "")
# https://stackoverflow.com/questions/34032855/rounding-scientific-notation-in-python
def precision_round(numbers, digits=3):
        """
    Parameters:
    -----------
    numbers : scalar, 1D , or 2D array(-like)
    digits: number of digits after decimal point

    Returns:
    --------
    out : same shape as numbers
    """
        import numpy as np

        numbers = np.asarray(np.atleast_2d(numbers))
        out_array = np.zeros(numbers.shape)  # the returning array

        for dim0 in range(numbers.shape[0]):
            powers = [int(f"{number:e}".split("e")[1]) for number in numbers[dim0, :]]
            out_array[dim0, :] = [
                round(number, -(int(power) - digits))
                for number, power in zip(numbers[dim0, :], powers)
            ]
            # returning the original shape of the `numbers`
        if out_array.shape[0] == 1:
                out_array = out_array[0, 0] if out_array.shape[1] == 1 else out_array[0, :]
        return out_array
# - - - - - - - SliceFromCenter3D - - - - - - - - - - - - - - -
def SliceFromCenter3D(A, m):
        N = np.shape(A)[0]
        m1 = m
        m2 = N - m
        return A[m1:m2, m1:m2, m1:m2]
# - - - - - - - SaveLikeFig2 - - - - - - - - - - - - - - -
def SaveImShowLikeFig(
    x, y, z, fName, xLbl, yLbl, ttLabel
):  # SaveLikeFig2(x,v,fName,xLbl,yLbl,ttLabel, legnds):
    fig, ax = plt.subplots()
    z_min, z_max = -np.abs(z).max(), np.abs(z).max()

    c = plt.imshow(
        z,
        cmap="Greens",
        vmin=z_min,
        vmax=z_max,
        extent=[x.min(), x.max(), y.min(), y.max()],
        interpolation="nearest",
        origin="lower",
    )
    plt.colorbar(c)

    plt.title(ttLabel, fontweight="bold", fontsize = 10)

    plt.xlabel(xLbl)
    plt.ylabel(yLbl)
    plt.show()

    ttlNew = ax.get_title()
    lxNew = ax.get_xlabel()
    lyNew = ax.get_ylabel()
    print(ttlNew)

    x = x.tolist()
    y = y.tolist()
    zlists = z.tolist()
    zJson = json.dumps(zlists)
    mdict = {
        "x": x,
        "y": y,
        "z": zJson,
        "xlabel": lxNew,
        "ylabel": lyNew,
        "title": ttlNew
        # , 'legend': lgnd
        ,
        "grid": True,
    }

    # print(mdict)
    saveDict(fName, mdict)
# - - - - - ReadImShowLikeFig- - - - - -
def ReadImShowLikeFig(fName, ccmap):
    myDic2 = readDict(fName)
    x = myDic2.get("x")
    y = myDic2.get("y")
    zJson = myDic2.get("z")
    z = json.loads(zJson)

    xl2 = myDic2.get("xlabel")
    yl2 = myDic2.get("ylabel")
    ttl2 = myDic2.get("title")

    print(f"title={ttl2}")
    print(f"xlabel={xl2}")
    print(f"ylabel={yl2}")

    # https://stackoverflow.com/questions/48639625/how-to-get-current-matplolib-plot-title

    fig, ax = plt.subplots()

    ax.set_title(ttl2)
    ax.set_xlabel(xl2)
    ax.set_ylabel(yl2)
    ax.grid(True)
    # https://www.geeksforgeeks.org/convert-python-list-to-numpy-arrays/
    xarr = np.array(x)
    yarr = np.array(y)
    zarr = np.array(z)
    # https://matplotlib.org/stable/gallery/color/colormap_reference.html

    z_min, z_max = -np.abs(zarr).max(), np.abs(zarr).max()
    c = plt.imshow(
        z,
        cmap=ccmap,
        vmin=z_min,
        vmax=z_max,
        extent=[xarr.min(), xarr.max(), yarr.min(), yarr.max()],
        interpolation="nearest",
        origin="lower",
    )
    plt.colorbar(c)
    plt.show()

    # after edit labels we have new xlabe, yLabel,title
    ttl2New = ax.get_title()
    xl2New = ax.get_xlabel()
    yl2New = ax.get_ylabel()
    zJson = json.dumps(z)
    mdict = {
        "x": x,
        "y": y,
        "z": zJson,
        "xlabel": xl2New,
        "ylabel": yl2New,
        "title": ttl2New,
        "grid": True,
    }

    saveDict(fName, mdict)
# - - - - - - - - - CalcIPR1- - - - - - - - -
def CalcIPR1Old(ex, ey, ez):
    print("Entering CalcIPR1...")
    # disp(nm0)
    # %fprintf('s4=%d, s22=%d,\n => IRP=%d 1/IRP=%d\n',s4,s22, IPR, 1/IPR)
    # fprintf('s4=%d, s22=%d,\n => IRP=%d\n 1/IRP=%d 1/IRP3=%d\n',s4,s22, IPR, 1/IPR, (1/IPR^(1/3)))
    N = np.shape(ex)[0]
    n0, n1, n2 = N, N, N
    s4, tmp2 = 0, 0

    for i, j in itertools.product(range(n0), range(n1)):
        for k in range(n2):
            E2 = ex[i, j, k] ** 2 + ey[i, j, k] ** 2 + ez[i, j, k] ** 2  # E^2
            s4 += E2**2  # integ(E^4); s4=sum(sum(sum(abs(data).^4)));
            tmp2 += E2  # integ(E^2)
    s22 = tmp2**2  # integ(E^2)^2      //s22=sum(sum(sum(abs(data).^2))).^2;
    IPR0 = 1e5 if s22 == 0 else s4 / s22  # * (N * N * N) #IPR=s4/s22 * N^3;
    IPR1 = 1 / IPR0
    L_loc = np.power(IPR0, -1.0 / 3)
    # return IPR
    print("Leaving CalcIPR1.")
    return (IPR0, L_loc)
# - - - - - - end CalcIPR1
# - - - - - - - - - CalcIPR2New- - - - - - - - -
def CalcIPR1(ex, ey, ez):
    print("Entering CalcIPR1...")
    from numpy import linalg as LA

    ax = LA.norm(ex) ** 2  # sqrt**2
    ay = LA.norm(ey) ** 2
    az = LA.norm(ez) ** 2

    bx = LA.norm(ex**2) ** 2  # sqrt**2
    by = LA.norm(ey**2) ** 2
    bz = LA.norm(ez**2) ** 2

    s22a = ax**2 + ay**2 + az**2
    s4a = bx + by + bz

    IPR0a = 1e5 if s22a == 0 else s4a / s22a  # * (N * N * N) #IPR=s4/s22 * N^3;

    L_loc = np.power(IPR0a, -1.0 / 3)
    print("Leaving CalcIPR1.")
    return (IPR0a, L_loc)
# - - - - - - end CalcIPR2
# - - - - - - - - VectCross - - - - - - - - - -
def VectCross(v1, v2):
        x = v1[1] * v2[2] - v1[2] * v2[1]
        y = v2[0] * v1[2] - v2[2] * v1[0]
        z = v1[0] * v2[1] - v1[1] * v2[0]
        return [x, y, z]
# - - - - - ReadLikeFig2- - - - - -
def ReadLikeFig2(fName):
    myDic2 = readDict(fName)
    x = myDic2.get("x")
    vJson = myDic2.get("v")
    v = json.loads(vJson)

    xl2 = myDic2.get("xlabel")
    yl2 = myDic2.get("ylabel")
    ttl2 = myDic2.get("title")
    lgnd2 = myDic2.get("legend")

    print(f"title={ttl2}")
    print(f"xlabel={xl2}")
    print(f"ylabel={yl2}")
    print(f"legend={lgnd2}")
    # grd2 = myDic2.get('grid')

    # https://stackoverflow.com/questions/48639625/how-to-get-current-matplolib-plot-title

    fig, ax = plt.subplots()
    rows = len(v)
    # columns = len(v[0])
    for i in range(rows):
        ax.plot(x, v[i])
    ax.set_title(ttl2)
    ax.set_xlabel(xl2)
    ax.set_ylabel(yl2)
    ax.grid(True)
    ax.legend(lgnd2)
    plt.show()

    # after edit labels we have new xlabe, yLabel,title
    ttl2New = ax.get_title()
    xl2New = ax.get_xlabel()
    yl2New = ax.get_ylabel()
    vJson = json.dumps(v)
    mdict = {
        "x": x,
        "v": vJson,
        "xlabel": xl2New,
        "ylabel": yl2New,
        "title": ttl2New,
        "legend": lgnd2,  # not changed
        "grid": True,
    }

# - - - - - - - SaveLikeFig2 - - - - - - - - - - - - - - -
def SaveLikeFig2(x, v, fName, xLbl, yLbl, ttLabel, legnds):
    fig, ax = plt.subplots()
    rows = len(v)
    # columns = len(v[0])
    for i in range(rows):
        ax.plot(x, v[i])
    xl = xLbl
    plt.xlabel(xl)
    yl = yLbl
    plt.ylabel(yl)
    ttl = ttLabel
    plt.title(ttl, fontsize = 10)
    lgnd = legnds
    plt.legend(lgnd)  # legend entries as seperate strings in a list
    plt.grid()
    plt.show()

    ttlNew = ax.get_title()
    lxNew = ax.get_xlabel()
    lyNew = ax.get_ylabel()
    print(ttlNew)

    x = x.tolist()
    vlists = v.tolist()
    vJson = json.dumps(vlists)
    mdict = {
        "x": x,
        "v": vJson,
        "xlabel": lxNew,
        "ylabel": lyNew,
        "title": ttlNew,
        "legend": lgnd,
        "grid": True,
    }

    # print(mdict)
    saveDict(fName, mdict)

# - - - - - - - - SaveLists_to_columnsCSV2- - - - - - - - - - - - - -
def SaveLists_to_columnsCSV2(filePath, list1, list2):
    import csv
    from itertools import zip_longest

    d = [list1, list2]
    export_data = zip_longest(*d, fillvalue="")
    with open(filePath, "w", encoding="ISO-8859-1", newline="") as myfile:
        wr = csv.writer(myfile)
        # wr.writerow(("List1", "List2"))
        wr.writerows(export_data)
    print(f"lists_to_columnsCSV: data is saved in: {filePath}")
    myfile.close()

# - - - - - - - - SaveLists_to_columnsCSV3- - - - - - - - - - - - - -
def SaveLists_to_columnsCSV3(filePath, list1, list2, list3):
    import csv
    from itertools import zip_longest

    d = [list1, list2, list3]
    export_data = zip_longest(*d, fillvalue="")
    with open(filePath, "w", encoding="ISO-8859-1", newline="") as myfile:
        wr = csv.writer(myfile)
        # wr.writerow(("List1", "List2"))
        wr.writerows(export_data)
    print(f"lists_to_columnsCSV: data is saved in: {filePath}")
    myfile.close()

# - - - - - - - - SaveLists_to_columnsCSV4- - - - - - - - - - - - - -
def SaveLists_to_columnsCSV4(filePath, list1, list2, list3, list4):
    import csv
    from itertools import zip_longest

    d = [list1, list2, list3, list4]
    export_data = zip_longest(*d, fillvalue="")
    with open(filePath, "w", encoding="ISO-8859-1", newline="") as myfile:
        wr = csv.writer(myfile)
        # wr.writerow(("List1", "List2"))
        wr.writerows(export_data)
    print(f"lists_to_columnsCSV: data is saved in: {filePath}")
    myfile.close()

# - - - - - - - - SaveLists_to_columnsCSV5- - - - - - - - - - - - - -
def SaveLists_to_columnsCSV5(filePath, list1, list2, list3, list4, list5):
    import csv
    from itertools import zip_longest

    d = [list1, list2, list3, list4, list5]
    export_data = zip_longest(*d, fillvalue="")
    with open(filePath, "w", encoding="ISO-8859-1", newline="") as myfile:
        wr = csv.writer(myfile)
        # wr.writerow(("List1", "List2"))
        wr.writerows(export_data)
    print(f"lists_to_columnsCSV: data is saved in: {filePath}")
    myfile.close()

# - - - - - - - - saveDict- - - - - - - - - - - - - -
def saveDict(fName, myDict):
    print(f"save/dump dict to file: {fName}")
    f = open(fName, "w+")
    f.write(json.dumps(myDict))

# - - - - - - - - readDict- - - - - - - - - - - - - -
def readDict(fName):
    # print("\nand to read the data back:\n")
    # os.system('cls')
    print(f"read dict from file: {fName}")
    f = open(fName, "r")
    return json.loads(f.read())

# - - - - - - - - StrToFloatFun- - - - - - - - - - - - - -
def StrToFloatFun(x):
    if type(x) is str:
        x = float(x)
    return x

# - - - - - - - - - - - - - - - - - - - -
def ColorPrintG(info):
    print(Fore.GREEN + info + Fore.RESET)

# - - - - - -
def ColorPrintY(info):
    print(Fore.YELLOW + info + Fore.RESET)

# - - - - - -
def ColorPrintR(info):
    print(Fore.RED + info + Fore.RESET)

# - - - - - -
def ColorPrintC(info):
    print(Fore.CYAN + info + Fore.RESET)

# - - - - - -
def ColorPrintM(info, sEnd=" "):
    print(Fore.MAGENTA + info + Fore.RESET, end=sEnd)

# region aux-2
# - - - - - - - - printListOfSocs - - - - - - - - - - - - - - - -
def printListOfSocs(grid, info: str):
    n = len(grid.sources)
    ColorPrintG(f"{info} list of sources({n}):")
    print(*(grid.sources), sep="\n")
    ColorPrintG("end of list- - - - - - -\n")


# - - - - - - - - print__Jqp - - - - - - - - - - - - - - - -
def print__Jqp(grid, info: str):
        n = len(grid.objects)

        tmp = grid.objects[0]
        # tmp2 = tmp._DrudeObject1__A
        tmp3 = tmp._DrudeObject1__jqp
        tmp4 = tmp._DrudeObject1__jqp[n // 2]

        max_jqp = np.max(tmp3)
        min_jqp = np.min(tmp3)

        print(f"{info} list of jqp({tmp3:=}):")
    # - - - - - - - - print__EE1 - - - - - - - - - - - - - - - -


def print__EE1(grid, info: str):
    n = len(grid.objects)

    tmp = grid.objects[0]
    # tmp2 = tmp._DrudeObject1__A
    tmp3 = tmp._DrudeObject1__jqp
    tmp4 = tmp._DrudeObject1__jqp[n // 2]
    print(f"{info} list of jqp({tmp3:=}):")


# - - - - - - - - printListOfObjects - - - - - - - - - - - - - - - -
def printListOfObjects(grid, info: str):
        n = len(grid.objects)

        tmp = grid.objects[0]
        tmp2 = tmp._DrudeObject1__A
        tmp3 = tmp._DrudeObject1__jqp
        tmp4 = tmp._DrudeObject1__jqp[0]
        ColorPrintC(f"{info} list of objects({n}):")

        # for obj in grid.objects:
        #   xx,yy,zz = obj.x, obj.x, obj.z #             s += str(obj)
        #   eeX = grid.E[xx,yy,zz,0]
        #   tmp=1

        print(*(grid.objects), sep="\n")
        ColorPrintG("end of list- - - - - - -\n")


# - - - - - - - - GetFieldInCylsObjects - - - - - - - - - - - - - - - -
def GetFieldInCylsObjects(grid, info: str):
    # get the field Ex, ... in boundaries of all cyls for current times t
    n = len(grid.objects)  # all cyls
    ColorPrintC(f"{info} list of objects (cyls) ({n}), {info}:")
    FieldsInObjs = []
    for obj in grid.objects:
        prm = obj.permittivity
        xx, yy, zz = obj.x, obj.x, obj.z  #             s += str(obj)
        plt.plot(xx, yy)
        plt.show()

        eeX, eeY, eeZ = (
            grid.E[xx, yy, zz, 0],
            grid.E[xx, yy, zz, 1],
            grid.E[xx, yy, zz, 2],
        )
        FieldsInObjs.append(eeX)
    return FieldsInObjs
    # print(*(grid.objects),sep='\n')
    # ColorPrintG('end of GetFieldInCylsObjects- - - - - - -\n')

    # def __str__(self):
    #     """string representation of the grid

    #     lists all the components and their locations in the grid.
    #     """
    #     s = repr(self) + "\n"
    #     if self.sources:
    #         s = s + "\nsources:\n"
    #         for src in self.sources:
    #             s += str(src)
    #     if self.detectors:
    #         s = s + "\ndetectors:\n"
    #         for det in self.detectors:
    #             s += str(det)
    #     if self.boundaries:
    #         s = s + "\nboundaries:\n"
    #         for bnd in self.boundaries:
    #             s += str(bnd)
    #     if self.objects:
    #         s = s + "\nobjects:\n"
    #         for obj in self.objects:
    #             s += str(obj)
    #     return s


# - - - - - - - show_images- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# https://stackoverflow.com/questions/41210823/using-plt-imshow-to-display-multiple-images
def show_images(images: list[np.ndarray]) -> None:
    n: int = len(images)
    f = plt.figure()
    for i in range(n):
        # Debug, plot figure
        f.add_subplot(1, n, i + 1)
        plt.imshow(images[i])
    plt.show(block=True)


# - - - - - - - RemovePMLfrom3D
def RemovePMLfrom3D(arr3D, pmlSize):
        # gridEner = bd.sum(grid.E ** 2 + grid.H ** 2, -1) #grid.grid_energy
        # amp3DSurf = self._amp3DSurf
        # EE = grid.E[:, :, :, 0] #Ez-x
        # EE = gridEner[:, :, :]
        # mm = self._pmlBgn; nn = grid.Nx #extract comp domain
        nn = np.shape(arr3D)[0]
        mm = pmlSize
        return arr3D[0 + mm : nn - mm, 0 + mm : nn - mm, 0 + mm : nn - mm]


# - - - - - - - RemovePMLfrom2D
def RemovePMLfrom2D(arr2D, pmlSize):
    # gridEner = bd.sum(grid.E ** 2 + grid.H ** 2, -1) #grid.grid_energy
    # amp3DSurf = self._amp3DSurf
    # EE = grid.E[:, :, :, 0] #Ez-x
    # EE = gridEner[:, :, :]
    # mm = self._pmlBgn; nn = grid.Nx #extract comp domain
    nn = np.shape(arr2D)[0]
    mm = pmlSize
    return arr2D[0 + mm : nn - mm, 0 + mm : nn - mm]


# - - - - - - - ChangeFileName - - - - - - - - - - - -
def ChangeFileName(fn, exten=".png"):
    # os.path.splitext("/path/to/some/file.txt")[0] ---> /path/to/some/file
    newFilePath = fn + exten
    i = 1
    while os.path.exists(newFilePath) == True:
        newFilePath = f"{fn}({i}){exten}"
        i += 1
    return newFilePath
    # print(os.path.splitext("/path/to/some/file.txt")[0])
    # Prints: /path/to/some/file


# - - - - - - - CalcFFT
def CalcFFT(N1, tStepODE, P_aXArr, tIntern1, info):
    import scipy.fftpack

    print("Start FFT:")
    # Number of samplepoints
    # N = int(max(tAll)/tStepODE) #100 #600
    N = int(1 / tStepODE)  # 100 #600

    # sample spacing
    T = 1.0 / 800.0
    print(f"FFT: N={N}, T={T:0.3E}, N*T={N*T:0.3E}")
    x = tIntern1  # np.linspace(0.0, N*T, N)
    x = np.linspace(0.0, N * T, N)
    y = N1 - np.mean(N1)
    # plt.plot_date(y)

    yf = scipy.fftpack.fft(y)
    xf = np.linspace(0.0, 1.0 / (2.0 * T), N // 2)

    y2 = P_aXArr - np.mean(P_aXArr)
    yf2 = scipy.fftpack.fft(y2)

    print("End FFT.")
    fig, ax = plt.subplots()
    ax.plot(xf, 2.0 / N * np.abs(yf[: N // 2]), "--o", label="N1")
    ax.plot(xf, 2.0 / N * np.abs(yf2[: N // 2]), "--*", label="Px")
    plt.grid()
    plt.legend(loc="best")
    plt.title(f"FFT: {info}", fontsize = 10)
    plt.show()


# - - - - - - - CalcFFT2
def CalcFFT2(N1, tStepODE, P_aX, tIntern1, IntenFld, t2, info, savePlot, fName):
        import scipy.fftpack

        print("Start FFT:")
        # Number of samplepoints
        # N = int(max(tAll)/tStepODE) #100 #600
        nFft = int(1 / tStepODE)  # 100 #600

        xx = tIntern1  # np.arange(0,1,tStepODE)
        plt.plot(xx, N1, label="N1")
        plt.plot(xx, P_aX, label="P_x")
        # plt.plot(t2, IntenFld, label='IntFld')

        from scipy.ndimage.filters import gaussian_filter1d

        Ismoothed = gaussian_filter1d(IntenFld, sigma=1.25 - 0.05)
        plt.plot(t2, Ismoothed, label="IntFld")

        _extracted_from_CalcFFT2_19("N1,P_ax,IntFld: ", info, "time")
        if savePlot == True:
            fn = f"DataFFT_{fName}"
            # filePath = fn + ".png"
            # if os.path.exists(filePath):
            #     filePath = fn + "(1)" + ".png"
            filePath = ChangeFileName(fn)
            plt.savefig(filePath)
            print(f"Saved: {filePath}")
        plt.show()
        # sample spacing
        # T = 1.0 / 800.0
        T = 1.0 / 1200.0
        print(f"FFT: nFft={nFft}, T={T:0.3E}, nFft*T={nFft*T:0.3E}")
        x = tIntern1  # np.linspace(0.0, nFft*T, nFft)
        x = np.linspace(0.0, nFft * T, nFft)
        y = N1 - np.mean(N1)
        # plt.plot_date(y)

        yf = scipy.fftpack.fft(y)
        xf = np.linspace(0.0, 1.0 / (2.0 * T), nFft // 2)

        y2 = P_aX - np.mean(P_aX)
        yf2 = scipy.fftpack.fft(y2)

        # nFft3 = int(1/t2) #100 #600
        # y3=IntenFld-np.mean(IntenFld)
        # xf3 = np.linspace(0.0, 1.0/(2.0*T), nFft3//2)
        # yf3 = scipy.fftpack.fft(y3)

        print("End FFT.")
        fig, ax = plt.subplots()
        ax.plot(xf, 2.0 / nFft * np.abs(yf[: nFft // 2]), "--o", label="N1")
        ax.plot(xf, 2.0 / nFft * np.abs(yf2[: nFft // 2]), "--*", label="Px")
        _extracted_from_CalcFFT2_19("FFT: ", info, "xf")
        if savePlot == True:
                fn = f"FFT_{fName}"
                filePath = fn
                # i=1
                # while os.path.exists(filePath) == True:
                #     filePath = f"{fn}({i}).png"
                #     i += 1
                filePath = ChangeFileName(filePath)

                plt.savefig(filePath)
                print(f"Saved: {filePath}")
        yf0 = 2.0 / nFft * np.abs(yf[: nFft // 2])
        yf02 = 2.0 / nFft * np.abs(yf2[: nFft // 2])
        return (xf, yf0, yf02)


# TODO Rename this here and in `CalcFFT2`
def _extracted_from_CalcFFT2_19(arg0, info, arg2):
        plt.grid()
        plt.legend(loc="best")
        plt.title(f"{arg0}{info}", fontsize = 10)
        # plt.xlabel("Leprechauns")
        plt.xlabel(arg2)


# endregion
# - - - - class IndexTracker - -
class IndexTracker:
    def __init__(self, ax, X, info):
        self.ax = ax
        ax.set_title(info)

        self.X = X
        rows, cols, self.slices = X.shape
        self.ind = self.slices // 2

        slice1 = self.X[:, :, self.ind]
        m = max(abs(slice1.min().item()), abs(slice1.max().item()))
        # self.im = ax.imshow(slice1, vmin=-m, vmax=m, cmap="hsv")
        self.im = ax.imshow(slice1, interpolation="spline36", cmap="Accent")
        plt.colorbar(self.im, ax=ax)
        self.update()

    # - - - - - -
    def on_scroll(self, event):
        # print("%s %s" % (event.button, event.step))
        if event.button == "up":
            self.ind = (self.ind + 1) % self.slices
        else:
            self.ind = (self.ind - 1) % self.slices
        self.update()

    # - - - - - -
    def update(self):
            self.im.set_data(self.X[:, :, self.ind])
            self.ax.set_ylabel(f"x,  [z ->> {self.ind} (use wheel)]")
            self.ax.set_xlabel("y")
            self.ax.grid(True)
            # lower = self.X[:, :, self.ind].min().item()
            # upper = self.X[:, :, self.ind].max().item()
            # self.im.axes.set_xlim(lower, upper)
            # self.im.colorbar
            self.im.axes.figure.canvas.draw()  # OK
        # plt.colorbar(self.im, ax=self.ax)
        # self.im.colorbar
        # self.im.figure.canvas.draw()
# - - - - - - isPointInSpheres- - - - - - - - - - - - - - - - -
def isPointInSpheres(a,b,c,x0,y0,z0,r0):
    for ii, jj, kk in itertools.product(range(len(x0)), range(len(y0)), range(len(z0))):
        #https://site.ada.edu.az/~medv/acm/Docs%20e-olimp/Volume%2032/3171.htm
        #return (x - p.x)*(x - p.x) + (y - p.y)*(y - p.y) <= r * r;
        b1 = (x0[ii] - a)**2 + (y0[jj] - b)**2 + (z0[kk] - c)**2 <= r0[0] **2
        if b1 == True: #is internal point
            break
    return b1    
# - - - - - - - - isPointInCyls- - - - - - - - - - - - - - -
def isPointInCyls(a,b,c,x0,y0,z0,r0,hCyl):
    for ii, jj, kk in itertools.product(range(len(x0)), range(len(y0)), range(len(z0))):
        z0[kk] = hCyl
        #https://site.ada.edu.az/~medv/acm/Docs%20e-olimp/Volume%2032/3171.htm        
        b1 = (x0[ii] - a)**2 + (y0[jj] - b)**2 <= r0[0] **2 and z0[kk] < c
            # b1 = (x0[ii] - a)**2 + (y0[jj] - b)**2 <= r0[0] **2 and hCyl < c
        if b1: #is internal point
            break
    return b1    
# - - - - - - - data_for_cylinder_along_z- - - - - - - - - - - - - - - -
def data_for_cylinder_along_z(center_x,center_y,radius,height_z):
        z = np.linspace(0, height_z, 50)
        theta = np.linspace(0, 2*np.pi, 50)
        theta_grid, z_grid=np.meshgrid(theta, z)
        x_grid = radius*np.cos(theta_grid) + center_x
        y_grid = radius*np.sin(theta_grid) + center_y
        return x_grid,y_grid,z_grid 
# - - - - - -
def ScrollArray3D(arr3D, info, savePlot, fName):
    import matplotlib.pyplot as plt2

    fig, ax = plt2.subplots(1, 1)
    # X = arr3D #np.random.rand(20, 20, 40)
    tracker = IndexTracker(ax, arr3D, info)
    fig.canvas.mpl_connect("scroll_event", tracker.on_scroll)
    if savePlot == True:
        fn = fName
        # filePath = fn + ".png"
        # if os.path.exists(filePath):
        #     filePath = fn + "(1)" + ".png"
        filePath = ChangeFileName(fn)
        plt2.savefig(filePath)
        print(f"Saved: {filePath}")
    plt2.show()

# - - - - - - - - - GenerateCylPoints- - - - - - - - - - - - - - - -
def GenerateCylPoints(npoints=50, minPos=0, maxPos=20, radXY=30, seed=1):
    random.seed(seed)
    #minPos, maxPos = dltShft, grid.Nx - dltShft    
    phi = np.linspace(0, 2*np.pi, npoints, endpoint=False)
    listCicleX, listCicleY = radXY * np.cos(phi), radXY * np.sin(phi)    
    #listCicleX,listCicleY = x0+listCicleX, y0+listCicleY
    #plt.scatter(listCicleX, listCicleY, c='0.19')

    listRndZ = random.sample(range(minPos, maxPos), npoints)  # Returns a list of random numbers
    return listCicleX, listCicleY, listRndZ

# - - - - - - - - - GenerateBernulliPoints- - - - - - - - - - - - - - - -
# https://es.wikipedia.org/wiki/Lemniscata_de_Bernoulli
# https://en.wikipedia.org/wiki/Cassini_oval#:~:text=In%20geometry%2C%20a%20Cassini%20oval,constant%2C%20rather%20than%20the%20product.
# Cassinian curves and ovals of Cassini
# 
def GenerateBernulliPoints(npoints=50, minPos=0, maxPos=20, d=1, seed=1):
    random.seed(seed)   
    t = np.linspace(0, 2.04*np.pi, npoints, endpoint=False)
    s2 = np.sqrt(2)
    ss = np.sin(t)**2 + 1
    listCicleX=d*s2*np.cos(t)/ss
    listCicleY=listCicleX*np.sin(t)

    listRndZ = random.sample(range(minPos, maxPos), npoints)  # Returns a list of random numbers
    return listCicleX, listCicleY, listRndZ
# - - - - - - - - - GenerateCassiniPointsXYZ- - - - - - - - - - - - - - - -
def GenerateCassiniPointsXYZ(npoints=50, minPos=0, maxPos=20, bCassini=1, seed=1):
    x1, y1=[], []
    b=bCassini
    a=1    
    '''
    https://en.wikipedia.org/wiki/Cassini_oval
    r^4-2a^2 r^2 cos(2t) + (a^4-b^4)=0
    The curve depends, up to similarity, on e = b/a. When e < 1, the curve consists of two disconnected loops, 
    each of which contains a focus. When e = 1, the curve is the lemniscate of Bernoulli having the shape of 
    a sideways figure eight with a double point (specifically, a crunode) at the origin.[3][4] When e > 1, 
    the curve is a single, connected loop enclosing both foci. It is peanut-shaped for 
    1<e<{\sqrt {2} and convex for e>=sqrt(2).
    The limiting case of a -> 0 (hence e -> inf), in which case the foci coincide with each other, is a circle.
    '''
    n10=npoints
    if b >= a: #e = b/a. e = 1,lemniscate of Bernoulli. 
        #When e > 1, curve is a single, connected loop enclosing both foci
        for t1 in range(n10):
            t1=0.15*t1
            p2 = - a**2 * np.cos(2*t1)
            q = a**4-b**4            
            disc = b**4 -a**4*np.sin(2*t1)**2               
            rad1 = -p2+np.sqrt(disc)
            #rad2 = -p-np.sqrt(disc)
            rad = np.sqrt(rad1)            
            x1.append(rad*np.cos(t1))
            y1.append(rad*np.sin(t1))          
    
    if b<a: #e = b/a. When e < 1 two disconnected loops
        i=0
        disc = 100
        for t1 in range(400):
            t1 = 0.035*t1
            # if disc<1e-1:
            #     t1 = 0.000035*t1
            #t1 = np.arcsin(0.35*t1)

            p2 = - a**2*np.cos(2*t1)            
            disc = b**4 - a**4*np.sin(2*t1)**2 
            if disc < 0:  
                # t1 = 0.5*np.arcsin((b/a)**2) 
                # disc = np.abs (b**4 -a**4*np.sin(2*t1)**2)                    
                # ttmp=1      
                continue            
            
            rad1 = -p2+np.sqrt(disc)
            rad2 = -p2-np.sqrt(disc)
            #rad = np.real(rad1)
            #rad1 = np.amax(rad1, rad2) 
            rad1 = rad1 if rad1 >= rad2 else rad2
            if rad1<0:
                continue

            #rad = rad1
            rad = np.sqrt(rad1)
            i += 1
            
            x1.append(rad*np.cos(t1))
            y1.append(rad*np.sin(t1))

            if i>n10:
                break            

    random.seed(seed)  
    rrList = range(minPos, maxPos)
    #listRndZ = random.sample(rrList, npoints)  # Returns a list of random numbers OK
    #listRndZ = random.sample(rrList, min(npoints, len(rrList)))  # Returns a list of random numbers OK
    listRndZ = random.choices(rrList, k=npoints)  # Returns a list of random numbers OK

    #random_elements = random.choices(a_list, k=4)

    # random.sample(a_list, min(4, len(a_list)))
    # min(4, len(a_list))
    # min(4, len(a_list))
    #listRndZ = None $debug
    x1=np.array(x1); y1=np.array(y1);
    return x1, y1, listRndZ
# - - - - - - - - - - - -  - - - - - - - - - -
def CassiniSimple(x,b,a): # a->b. c->a
    y1 = np.sqrt(b**4+4*(a*x)**2)
    y = np.sqrt(y1-x**2-a**2)
    y=np.real(y)
    return y

'''
# - - - - - - - - - GenerateRandPoints- - - - - - - - - - - - - - - -
def GenerateCylPoints(npoints=50, minPos=0, maxPos=20, radXY=30, seed=1):
    random.seed(seed)
    listRndX = list(range(minPos, maxPos + 0))#Returns a list of random numbers
    listRndY = list(range(minPos, maxPos + 0))#Returns a list of random numbers
    listRndZ = list(range(minPos, maxPos + 0))#Returns a list of random numbers
    return listRndX, listRndY, listRndZ    
'''

# - - - - - - GenerateRandomSocsNxNz- - - - - - - - - - - - - - - -
def GenerateRandomSocsNxNz(NSouce, grid, periodSoc, seed: int, dltShft = 10):
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    random.seed(seed)
    
    minPos, maxPos = dltShft, grid.Nx - dltShft
    listRndX = random.sample(
        range(minPos, maxPos), NSouce
    )  # Returns a list of random numbers
    listRndY = random.sample(
        range(minPos, maxPos), NSouce
    )  # Returns a list of random numbers

    listRndZ = random.sample(
        range(minPos, maxPos), NSouce
    )  # Returns a list of random numbers
    
    #listRndZ = [40] * NSouce

    # periodSoc=self._wlengthSoc/3e8
    NSocsOutCyls = 0
    
    for i in range(1, NSouce + 1): # all socs
        i1 = i - 1
        # nnx50 = int(grid.Nx/2); nny50 = int(grid.Ny/2); nnz49 = int(grid.Nz/2)-1 #OK
        nnx50 = int(grid.Nx / 1)
        nny50 = int(grid.Ny / 1)
        nnz49 = int(grid.Nz / 1) - 1  # debug
        if listRndX[i1] == nnx50 or listRndY[i1] == nny50 or listRndZ[i1] == nnz49:
            listRndX[i1] = nnx50
            listRndY[i1] = nny50
            listRndZ[i1] = nnz49
        # tmp = grid[1,1,1].permittivity

        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1: # material
            nz0 = min(listRndZ[i1], nnz49)
            listRndZ[i1] = nz0
            # listRndZ = listRndZ[:int(shapeInvPerm[2]/2)]
            invPerm = grid.inverse_permittivity[
                listRndX[i1], listRndY[i1], listRndZ[i1], 1
            ]
        else: #vacuum
            invPerm = grid.inverse_permittivity[listRndX[i1], listRndY[i1], 0, 1]

        if invPerm == 1.0:  # is vacuum, beyond of material 
            if shapeInvPerm[2] > 1:
                grid[
                    listRndX[i1], listRndY[i1], listRndZ[i1]  # <--- insert socs in rand positions
                ] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            else:
                grid[listRndX[i1], listRndY[i1], 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            NSocsOutCyls += 1

                    # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
        else:
            tmp77 = 1
    # Cluster3D(coordinates,23+1)

    return [grid, NSouce, NSocsOutCyls]

# - - - - - - GenerateCicleSocsNxNz- - - - - - - - - - - - - - - -
def GenerateCicleSocsNxNz(NSouce, grid, periodSoc, seed: int, dltShft = 10, disp=50, radXY=25):
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of Cicle sources = {NSouce}")
    random.seed(seed)
    
    minPos, maxPos = dltShft, grid.Nx - dltShft   
   
    npoints = NSouce
    phi = np.linspace(0, 2*np.pi, npoints, endpoint=False)
    listCicleX, listCicleY = radXY * np.cos(phi), radXY * np.sin(phi)
    x0, y0 = disp, disp 

    listCicleX,listCicleY = x0+listCicleX, y0+listCicleY
    #plt.scatter(listCicleX, listCicleY, c='0.19')


    listRndZ = random.sample(
        range(minPos, maxPos), NSouce
    )  # Returns a list of random numbers
    #listRndZ = [50] * NSouce
    # periodSoc=self._wlengthSoc/3e8
    NSocsOutCyls = 0
    
    for i in range(1, NSouce + 1): # all socs
        i1 = i - 1
        # nnx50 = int(grid.Nx/2); nny50 = int(grid.Ny/2); nnz49 = int(grid.Nz/2)-1 #OK
        nnx50 = int(grid.Nx / 1)
        nny50 = int(grid.Ny / 1)
        nnz49 = int(grid.Nz / 1) - 1  # debug
        if listCicleX[i1] == nnx50 or listCicleY[i1] == nny50 or listRndZ[i1] == nnz49:
            listCicleX[i1] = nnx50
            listCicleY[i1] = nny50
            listRndZ[i1] = nnz49
        # tmp = grid[1,1,1].permittivity

        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1: # material
            nz0 = min(listRndZ[i1], nnz49)
            listRndZ[i1] = nz0
            # listRndZ = listRndZ[:int(shapeInvPerm[2]/2)]
            invPerm = grid.inverse_permittivity[
                int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1]), 1
            ]
        else: #vacuum
            invPerm = grid.inverse_permittivity[int(listCicleX[i1]), int(listCicleY[i1]), 0, 1]

        if invPerm == 1.0:  # is vacuum, beyond of material 
            if shapeInvPerm[2] > 1:
                grid[
                    int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1])  # <--- insert socs in rand positions
                ] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            else:
                grid[int(listCicleX[i1]), int(listCicleY[i1]), 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            NSocsOutCyls += 1

                    # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
        else:
            tmp77 = 1
    # Cluster3D(coordinates,23+1)

    return [grid, NSouce, NSocsOutCyls]

# - - - - - - GenerateCicleSocs2D- - - - - - - - - - - - - - - -
def GenerateCicleSocs2D(NSouce, grid, periodSoc, seed, randRegime=0, dltShft = 10, disp=50, radXY=25, regimSocs="Cyl", scaleInXY=10):
        # sourcery skip: low-code-quality
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")

    if regimSocs == "Rand": #random socs
        listCicleX, listCicleY, listRndZ = \
            GenerateCylPoints(npoints=NSouce, minPos=dltShft, maxPos=grid.Nx - dltShft, radXY=radXY, seed=seed)    
    else: #generate CassiniPoints socs
        if regimSocs == "Cassini":         
            #b=radXY , a=1                      
            listCicleX, listCicleY, listRndZ = \
                GenerateCassiniPointsXYZ(npoints=NSouce, minPos=dltShft, maxPos=grid.Nx - dltShft, bCassini=radXY, seed=seed)
            listCicleX, listCicleY = scaleInXY*listCicleX, scaleInXY*listCicleY
             
    x0, y0 = disp, disp 
    listCicleX, listCicleY = x0+listCicleX, y0+listCicleY        
    
    NSocsOutCyls = 0
    for i in range(1, NSouce + 1):
        i1 = i - 1
        # condBad = listCicleX[i1] == np.nan or listCicleY[i1] == np.nan
        condBad = i1 >= len(listCicleX) or i1 >= len(listCicleY)

        if condBad == True:
             continue
        # if listRndZ[i1] >= grid.Nz:
        #     continue

        #if 0: # debug, must be 1.
        if listCicleX[i1] == 50 or listCicleY[i1] == 50 or listRndZ[i1] == 49:
                listCicleX[i1] = 52
                listCicleY[i1] = 52
                listRndZ[i1] = 48
        
        # comment off for debug
        shapeInvPerm = np.shape(grid.inverse_permittivity)
        
        if shapeInvPerm[2] > 1:
            invPerm = grid.inverse_permittivity[
                int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1]), 1
            ]
        else:
            invPerm = grid.inverse_permittivity[int(listCicleX[i1]), int(listCicleY[i1]), 0, 1]

        if invPerm == 1.0:  # beyond of material with invPerm<1
            if shapeInvPerm[2] > 1:
                grid[
                    int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1])
                ] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            else:
                grid[int(listCicleX[i1]), int(listCicleY[i1]), 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            NSocsOutCyls += 1

                    # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
        else:
            tmp77 = 1
    # - - -  end for i1
            
    return [grid, NSouce, NSocsOutCyls]

# - - - - - - GenerateRandomSocs2D new- - - - - - - - - - - - - - - -
def GenerateRandomSocs2D_new(NSouce, grid, periodSoc, seed: int, dltShft=10):
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    random.seed(seed)
    
    minPos, maxPos = dltShft, grid.Nx - dltShft
    # listRndX = random.sample(
    #     range(minPos, maxPos), NSouce
    # )  # Returns a list of random numbers
    random.seed(seed)
    rrList = range(minPos, maxPos)
    listRndX = random.choices(rrList, k=NSouce) 

    # listRndY = random.sample(
    #     range(minPos, maxPos), NSouce        
    # )  # Returns a list of random numbers
    random.seed(seed)
    rrList = range(minPos, maxPos)
    listRndY = random.choices(rrList, k=NSouce) 


    # listRndZ = random.sample(
    #     range(minPos, maxPos), NSouce
    # )  # Returns a list of random numbers
    random.seed(seed)
    rrList = range(minPos, maxPos)
    listRndZ = random.choices(rrList, k=NSouce) 
    # periodSoc=self._wlengthSoc/3e8
    NSocsOutCyls = 0

    # dd=[]
    # for i in range(5):
    #     dd.append([listX[i],listY[i],listZ[i]])
    # coordinates=[]
    # for i in range(len(listRndX)):
    # coordinates.append([listRndX[i],listRndY[i],listRndZ[i]])
    for i in range(1, NSouce + 1):
        i1 = i - 1
        if listRndX[i1] == 50 or listRndY[i1] == 50 or listRndZ[i1] == 49:
            listRndX[i1] = 52
            listRndY[i1] = 52
            listRndZ[i1] = 48
        # tmp = grid[1,1,1].permittivity

        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1:
            invPerm = grid.inverse_permittivity[
                listRndX[i1], listRndY[i1], listRndZ[i1], 1
            ]
        else:
            invPerm = grid.inverse_permittivity[listRndX[i1], listRndY[i1], 0, 1]
        if invPerm == 1.0:  # beyond of material with invPerm<1
            if shapeInvPerm[2] > 1:
                grid[
                    listRndX[i1], listRndY[i1], listRndZ[i1]
                ] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            else:
                grid[listRndX[i1], listRndY[i1], 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            NSocsOutCyls += 1

                    # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
        else:
            tmp77 = 1
    # Cluster3D(coordinates,23+1)

    return (grid, NSouce, NSocsOutCyls)

# - - - - - - GenerateRandomSocs2D old - - - - - - - - - - - - - - -
def GenerateRandomSocs2D(NSouce, grid, periodSoc, seed: int, dltShft=10):
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    random.seed(seed)
    
    minPos, maxPos = dltShft, grid.Nx - dltShft
    listRndX = random.sample(
        range(minPos, maxPos), NSouce
    )  # Returns a list of random numbers
    # random.seed(seed)
    # rrList = range(minPos, maxPos)
    # listRndX = random.choices(rrList, k=NSouce) 

    listRndY = random.sample(
        range(minPos, maxPos), NSouce        
    )  # Returns a list of random numbers
    # random.seed(seed)
    # rrList = range(minPos, maxPos)
    # listRndY = random.choices(rrList, k=NSouce) 


    listRndZ = random.sample(
        range(minPos, maxPos), NSouce
    )  # Returns a list of random numbers
    NSocsOutCyls = 0
    
    for i in range(1, NSouce + 1):
        i1 = i - 1
        if listRndX[i1] == 50 or listRndY[i1] == 50 or listRndZ[i1] == 49:
            listRndX[i1] = 52
            listRndY[i1] = 52
            listRndZ[i1] = 48
        # tmp = grid[1,1,1].permittivity

        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1:
            invPerm = grid.inverse_permittivity[
                listRndX[i1], listRndY[i1], listRndZ[i1], 1
            ]
        else:
            invPerm = grid.inverse_permittivity[listRndX[i1], listRndY[i1], 0, 1]

        if invPerm == 1.0:  # beyond of material with invPerm<1
            if shapeInvPerm[2] > 1:
                grid[
                    listRndX[i1], listRndY[i1], listRndZ[i1]
                ] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            else: #shapeInvPerm[2] <= 1
                grid[listRndX[i1], listRndY[i1], 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            NSocsOutCyls += 1

                    # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
        else:
            tmp77 = 1
    # Cluster3D(coordinates,23+1)

    return (grid, NSouce, NSocsOutCyls)
# - - - - - - GenerateRandomSocs3D new- - - - - - - - - - - - - - - -
def GenerateRandomSocs3D(NSouce, grid, periodSoc, seed, randRegime=0, dltShft = 10, isSocsOnlyOut_CNT = True):
        # sourcery skip: low-code-quality
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    random.seed(seed)

    minPos, maxPos = dltShft, grid.Nx - dltShft

    if randRegime == 0:
        listRndX = list(
            range(minPos, maxPos + 1)
        )  # (range(minPos, maxPos), NSouce)	#Returns a list of random numbers
        listRndY = list(
            range(minPos, maxPos + 1)
        )  # (range(minPos, maxPos), NSouce)	#Returns a list of random numbers
        listRndZ = list(
            range(minPos, maxPos + 1)
        )  # (range(minPos, maxPos), NSouce)	#Returns a list of random numbers

    if randRegime == 1:
        rrList = range(minPos, maxPos)
         
        # listRndX = random.sample(
        #     range(minPos, maxPos), NSouce
        # )  # Returns a list of random numbers
        random.seed()
        listRndX = random.choices(rrList, k=NSouce)


        # listRndY = random.sample(
        #     range(minPos, maxPos), NSouce
        # )  # Returns a list of random numbers
        random.seed()
        listRndY = random.choices(rrList, k=NSouce)

        
        # listRndZ = random.sample(
        #     range(minPos, maxPos), NSouce
        # )  # Returns a list of random numbers
        random.seed()
        listRndZ = random.choices(rrList, k=NSouce)

    # periodSoc=self._wlengthSoc/3e8
    NSocsOutCyls = 0

    # dd=[]
    # for i in range(5):
    #     dd.append([listX[i],listY[i],listZ[i]])
    # coordinates=[]
    # for i in range(len(listRndX)):
    # coordinates.append([listRndX[i],listRndY[i],listRndZ[i]])
    for i in range(1, NSouce + 1):
        i1 = i - 1
        # print(f"{listRndX[i1]=}, {listRndY[i1]=}, {listRndZ[i1]=}")

        if listRndZ[i1] >= grid.Nz:
            continue

        if listRndX[i1] == 50 or listRndY[i1] == 50 or listRndZ[i1] == 49:
            listRndX[i1] = 52
            listRndY[i1] = 52
            listRndZ[i1] = 48
        # tmp = grid[1,1,1].permittivity

        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1:
            # if(i1<len(listRndZ)):
            shp3 = np.shape(grid.inverse_permittivity)
            if listRndZ[i1] < shp3[2]:
                invPerm = grid.inverse_permittivity[
                    listRndX[i1], listRndY[i1], listRndZ[i1], 1
                ]
        else:
            invPerm = grid.inverse_permittivity[listRndX[i1], listRndY[i1], 0, 1]

        if isSocsOnlyOut_CNT == True: #insert socs only out of CNT   
            if invPerm == 1.0:  # beyond of material with invPerm<1
                if shapeInvPerm[2] > 1: # is material is not vacuum
                    grid[listRndX[i1], listRndY[i1], listRndZ[i1]] = fdtd.PointSource(
                        period=periodSoc,
                        name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                    )
                else: #shapeInvPerm[2] <= 1 # is vacuum
                    grid[listRndX[i1], listRndY[i1], 0] = fdtd.PointSource(
                        period=periodSoc,
                        name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                    )
                NSocsOutCyls += 1

                        # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
            else:
                tmp77 = 1
        else: #insert all socs in all the positions
            grid[listRndX[i1], listRndY[i1], listRndZ[i1]] = fdtd.PointSource(
                        period=periodSoc,
                        name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                    )  
            NSocsOutCyls += 1

    # Cluster3D(coordinates,23+1)

    return [grid, NSouce, NSocsOutCyls]
# - - - - - - GenerateRandomSocs3D old- - - - - - - - - - - - - - - -
def GenerateRandomSocs3D_old(NSouce, grid, periodSoc, seed, randRegime=0, dltShft = 10):
        # sourcery skip: low-code-quality
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    random.seed(seed)

    minPos, maxPos = dltShft, grid.Nx - dltShft

    if randRegime == 0:
        listRndX = list(
            range(minPos, maxPos + 1)
        )  # (range(minPos, maxPos), NSouce)	#Returns a list of random numbers
        listRndY = list(
            range(minPos, maxPos + 1)
        )  # (range(minPos, maxPos), NSouce)	#Returns a list of random numbers
        listRndZ = list(
            range(minPos, maxPos + 1)
        )  # (range(minPos, maxPos), NSouce)	#Returns a list of random numbers

    if randRegime == 1:
        rrList = range(minPos, maxPos)
         
        listRndX = random.sample(
            range(minPos, maxPos), NSouce
        )  # Returns a list of random numbers
        # random.seed()
        # listRndX = random.choices(rrList, k=NSouce)


        listRndY = random.sample(
            range(minPos, maxPos), NSouce
        )  # Returns a list of random numbers
        # random.seed()
        # listRndY = random.choices(rrList, k=NSouce)

        
        listRndZ = random.sample(
            range(minPos, maxPos), NSouce
        )  # Returns a list of random numbers
        # random.seed()
        # listRndZ = random.choices(rrList, k=NSouce)

    # periodSoc=self._wlengthSoc/3e8
    NSocsOutCyls = 0

    # dd=[]
    # for i in range(5):
    #     dd.append([listX[i],listY[i],listZ[i]])
    # coordinates=[]
    # for i in range(len(listRndX)):
    # coordinates.append([listRndX[i],listRndY[i],listRndZ[i]])
    for i in range(1, NSouce + 1):
        i1 = i - 1
        # print(f"{listRndX[i1]=}, {listRndY[i1]=}, {listRndZ[i1]=}")

        if listRndZ[i1] >= grid.Nz:
            continue

        if listRndX[i1] == 50 or listRndY[i1] == 50 or listRndZ[i1] == 49:
            listRndX[i1] = 52
            listRndY[i1] = 52
            listRndZ[i1] = 48
        # tmp = grid[1,1,1].permittivity

        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1:
            # if(i1<len(listRndZ)):
            shp3 = np.shape(grid.inverse_permittivity)
            if listRndZ[i1] < shp3[2]:
                invPerm = grid.inverse_permittivity[
                    listRndX[i1], listRndY[i1], listRndZ[i1], 1
                ]
        else:
            invPerm = grid.inverse_permittivity[listRndX[i1], listRndY[i1], 0, 1]
        if invPerm == 1.0:  # beyond of material with invPerm<1
            if shapeInvPerm[2] > 1: # is material is not vacuum
                grid[listRndX[i1], listRndY[i1], listRndZ[i1]] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            else: #shapeInvPerm[2] <= 1 # is vacuum
                grid[listRndX[i1], listRndY[i1], 0] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )
            NSocsOutCyls += 1

                    # coordinates.append([listRndX[i1],listRndY[i1],listRndZ[i1]])
        else:
            tmp77 = 1
    # Cluster3D(coordinates,23+1)

    return [grid, NSouce, NSocsOutCyls]
# - - - - - - GenerateCicleSocs3D- - - - - - - - - - - - - - - -
def GenerateCicleSocs3D(NSouce, grid, periodSoc, seed, randRegime=0, dltShft = 10, disp=50, radXY=25, regimSocs="Cyl"
                        , scaleInXY=10, isSocsOnlyOut_CNT = True):
        # sourcery skip: low-code-quality
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"BGN-Warning: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    '''
    if 1:
        listCicleX, listCicleY, listRndZ = \
            GenerateCylPoints(npoints=NSouce, minPos=dltShft, maxPos=grid.Nx - dltShft, radXY=radXY, seed=seed)
        x0, y0 = disp, disp 
        #listCicleX,listCicleY = np.array(listCicleX),np.array(listCicleY)

        listCicleX,listCicleY = x0+listCicleX, y0+listCicleY    
        #listCicleX,listCicleY = list(listCicleX), list(listCicleY)
    else:
#---------------------------------------------
        random.seed(seed)

        minPos, maxPos = dltShft, grid.Nx - dltShft

        npoints = NSouce
        phi = np.linspace(0, 2*np.pi, npoints, endpoint=False)
        listCicleX, listCicleY = radXY * np.cos(phi), radXY * np.sin(phi)
        x0, y0 = disp, disp 

        listCicleX,listCicleY = x0+listCicleX, y0+listCicleY

        listRndZ = random.sample(
            range(minPos, maxPos), NSouce
        )  # Returns a list of random numbers
    '''
    if regimSocs == "RandCyl": #random socs
        listCicleX, listCicleY, listRndZ = \
            GenerateCylPoints(npoints=NSouce, minPos=dltShft, maxPos=grid.Nx - dltShft, radXY=radXY, seed=seed)    
    else: #generate CassiniPoints socs
        if regimSocs == "Cassini": 
        # listCicleX, listCicleY, listRndZ = \
        #     GenerateBernulliPoints(npoints=NSouce, minPos=dltShft, maxPos=grid.Nx - dltShft, d=20, seed=seed) 
            b=radXY           
            #b=1.031   
            #scaleInXY=10        
            listCicleX, listCicleY, listRndZ = \
                GenerateCassiniPointsXYZ(npoints=NSouce, minPos=dltShft, maxPos=grid.Nx - dltShft, bCassini=b, seed=seed)
            listCicleX, listCicleY = scaleInXY*listCicleX, scaleInXY*listCicleY
             
    x0, y0 = disp, disp 
    listCicleX,listCicleY = x0+listCicleX, y0+listCicleY          
#---------------------------------------------
    
    NSocsOutCyls = 0
    for i in range(1, NSouce + 1):
        i1 = i - 1
        if listRndZ[i1] >= grid.Nz:
            continue
        
        nnx50 = int(grid.Nx / 1)
        nny50 = int(grid.Ny / 1)
        nnz49 = int(grid.Nz / 1) - 1  # debug
        if listCicleX[i1] == nnx50 or listCicleY[i1] == nny50 or listRndZ[i1] == nnz49:
            listCicleX[i1] = nnx50
            listCicleY[i1] = nny50
            listRndZ[i1] = nnz49        

        if 0:   # for debug: insert socs without InvPerm 
            grid[listCicleX[i1], listCicleY[i1], listRndZ[i1]] = fdtd.PointSource(
                    period=periodSoc,
                    name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                )

        # comment off for debug
        shapeInvPerm = np.shape(grid.inverse_permittivity)
        if shapeInvPerm[2] > 1:            
            shp3 = np.shape(grid.inverse_permittivity)
            if listRndZ[i1] < shp3[2]:
                invPerm = grid.inverse_permittivity[                    
                    int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1]), 1
                ]
        else:            
            invPerm = grid.inverse_permittivity[listCicleX[i1], listCicleY[i1], 0, 1]

        #if 0: #insert socs only out o CNT   
        if isSocsOnlyOut_CNT == True:
            if invPerm == 1.0:  # beyond of material with invPerm<1        
                if shapeInvPerm[2] > 1: # is material is not vacuum            
                    grid[int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1])] = fdtd.PointSource(
                        period=periodSoc,
                        name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                    )
                else: #shapeInvPerm[2] <= 1 # is vacuum
                    grid[int(listCicleX[i1]), int(listCicleY[i1]), 0] = fdtd.PointSource(
                        period=periodSoc,
                        name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                    )
                NSocsOutCyls += 1
                        
            else:
                tmp77 = 1  
        else: # insert all
            grid[int(listCicleX[i1]), int(listCicleY[i1]), int(listRndZ[i1])] = fdtd.PointSource(
                        period=periodSoc,
                        name=f"pntsoc{str(listCicleX[i1])}{str(listCicleY[i1])}{str(listRndZ[i1])}->{str(i)}",
                    )   
            NSocsOutCyls += 1

    return [grid, NSouce, NSocsOutCyls]
# - - - - - - - - - - - - - - - - - - - - - - - - -
def Cluster3D(coordinates, eps, info, xClustPlot, yClustPlot, zClustPlot):
    # https://stackoverflow.com/questions/56062673/clustering-the-3d-points-when-given-the-x-y-z-coordinates-using-dbscan-algorithm
    import numpy as np
    import matplotlib.pyplot as plt

    np.random.seed(1) #bgn avoid

    # %matplotlib inline
    from mpl_toolkits.mplot3d import Axes3D
    from sklearn.cluster import DBSCAN

    data = np.array(coordinates)

    model = DBSCAN(eps=eps, min_samples=2)
    model.fit_predict(data)
    pred = model.fit_predict(data)

    print(f"\tnumber of cluster found: {len(set(model.labels_))}")
    print("\tcluster for each point: ", model.labels_)

    fig = plt.figure()
    # ax = Axes3D(fig)

    
#ax = fig.gca(projection='3d')
    ax = fig.add_subplot(projection = '3d')

    # fig.set_size(14)
    fig.add_axes(ax)
    ax.scatter(
        data[:, 0],
        data[:, 1],
        data[:, 2],
        c=model.labels_,
        s=70,
        cmap="jet",
        alpha=0.85,
    )
    ax.view_init(azim=200)
    ax.patch.set_alpha(0.95)

    
     #ax.set_title("Data Analysis ")
    fSize = 14
    # ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_zlabel('z',fontsize=fSize);
    ax.set_xlabel("x", fontsize=fSize)
    ax.set_ylabel("y", fontsize=fSize)
    ax.set_zlabel("z", fontsize=fSize)
    ax.set_title(info, fontsize=fSize)
    # https://www.geeksforgeeks.org/how-to-set-tick-labels-font-size-in-matplotlib/
    ax.tick_params(axis="x", labelsize=fSize)
    ax.tick_params(axis="y", labelsize=fSize)
    ax.tick_params(axis="z", labelsize=fSize)
        
    if zClustPlot is not None:
        ax.plot(xClustPlot, yClustPlot, zClustPlot, ':')
    else:
        if xClustPlot is not None:
            ax.plot(xClustPlot, yClustPlot, ':')
    # plt.xticks(fontsize=fSize); plt.yticks(fontsize=fSize); #plt.zticks(fontsize=fSize);
    plt.title(info, fontsize = 10)
    plt.show()
# - - - - - - - - - - - - - - - - - - - - - - - - -
def Cluster3DOld(coordinates, eps):
        # https://stackoverflow.com/questions/56062673/clustering-the-3d-points-when-given-the-x-y-z-coordinates-using-dbscan-algorithm
        import numpy as np
        import matplotlib.pyplot as plt

        # %matplotlib inline
        from mpl_toolkits.mplot3d import Axes3D
        from sklearn.cluster import DBSCAN

        data = np.array(coordinates)

        # fig = plt.figure()
        # ax = Axes3D(fig, auto_add_to_figure=False)
        # fig.add_axes(ax)
        # ax.scatter(data[:,0], data[:,1], data[:,2], s=70, cmap="jet")
        # ax.view_init(azim=200)
        # ax.set_alpha(1)
        # plt.xlabel('x');plt.ylabel('y'); #plt.zlabel('z');

        # plt.show()

        model = DBSCAN(eps=eps, min_samples=2)
        model.fit_predict(data)
        pred = model.fit_predict(data)

        print(f"\tnumber of cluster found: {len(set(model.labels_))}")
        print("\tcluster for each point: ", model.labels_)

        fig = plt.figure()
        # ax = Axes3D(fig)
        ax = Axes3D(fig, auto_add_to_figure=False)
        fig.add_axes(ax)
        ax.scatter(
            data[:, 0],
            data[:, 1],
            data[:, 2],
            c=model.labels_,
            s=70,
            cmap="jet",
            alpha=0.85,
        )
        ax.view_init(azim=200)
        plt.xlabel("x")
        plt.ylabel("y")
        # plt.zlabel('z');
        ax.patch.set_alpha(0.95)
        plt.show()
# - - - - - - GenerateTwoQD- - - - - - - - - - - - - - - -
def GenerateTwoQD(NSouce, grid, periodSoc, seed, ampls, spaceShift=None):
    if spaceShift is None:
        spaceShift = [10, 30, 10]
    nTmp = 10
    hPml = 10
    if NSouce > grid.Nx - hPml - nTmp:
        print(
            f"Error: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}"
        )
        NSoc = grid.Nx - hPml - nTmp
    print(f"Number of sources = {NSouce}")
    # random.seed(seed)
    listRndX = []
    listRndY = []
    listRndZ = []

    shx, shy, shz = spaceShift[0], spaceShift[1], spaceShift[2]
    shx, shy, shz = int(shx), int(shy), int(shz)
    listRndX = [50 + shx, 50 - shx]
    listRndY = [50 + shy, 50 - shy]
    listRndZ = [48 + shz, 48 - shz]
    NSocsOutCyls = NSouce
    for i in range(1, NSouce + 1):  # OK!
        # for i in range(1,NSouce+0): #debug, use only 1 soc!
        # for i in range(1+1,NSouce+1): #debug, use only 1 soc!
        i1 = i - 1
        grid[listRndX[i1], listRndY[i1], listRndZ[i1]] = fdtd.PointSource(
            period=periodSoc,
            amplitude=ampls[i1],
            name=f"pntsoc{str(listRndX[i1])}{str(listRndY[i1])}{str(listRndZ[i1])}->{str(i)}",
        )
    return [grid, NSouce, NSocsOutCyls]
# - - - - - - CreateOneCylinder- - - - - - - - - - - - - - - -
def CreateOneCylinder(nSystemSize, diameter, hCyl, refrInd, conductivity, grid, info):
    diamCyl = diameter  # xMax-xMin=yMax-yMin
    radCyl = int(diamCyl / 2)
    # hCyl = nSystemSize-2*10
    nSystemCenter = int(nSystemSize / 2)
    xMin = nSystemCenter - radCyl
    xMax = nSystemCenter + radCyl

    yMin = nSystemCenter - radCyl
    yMax = nSystemCenter + radCyl

    zMin = 10
    zMax = nSystemSize - 2 * 10
    refractive_index = 1.7 * 3
    x = y = np.linspace(-1, 1, diamCyl)
    X, Y = np.meshgrid(x, y)
    circle_mask = X**2 + Y**2 < 1  # <<============

    permittivity = np.ones((diamCyl, diamCyl, hCyl - 8, 3)) + circle_mask[
        :, :, None, None
    ] * (
        refrInd**2 - 1
    )  ### 6
    # grid[xMin:xMax, yMin:yMax, zMin:zMax+10] = fdtd.Object(permittivity=permittivity, name="Cylinder: "+info)
    grid[xMin:xMax, yMin:yMax, zMin : zMax + 10] = fdtd.AbsorbingObject(
        permittivity=permittivity, conductivity=conductivity
    )  # , name="Absorb.cylinder: " + info)
    return grid
# - - - - - - - WalledOneCylinder- - - - - - - - - - - - - - -
def WalledOneCylinder(
    nSystemSize,
    diameterExt,
    wallWidth,
    hCyl,
    indRefrExt,
    indRefrInt,
    conductivityExt,
    conductivityInt,
    grid,
    info,
):
        grid = CreateOneCylinder(
            nSystemSize,
            diameter=diameterExt,
            hCyl=hCyl,
            refrInd=indRefrExt,
            conductivity=conductivityExt,
            grid=grid,
            info=f"{info} Extern.",
        )
        diameterInt = diameterExt - 2 * wallWidth
        grid = CreateOneCylinder(
            nSystemSize,
            diameter=diameterInt,
            hCyl=hCyl,
            refrInd=indRefrInt,
            conductivity=conductivityInt,
            grid=grid,
            info=f"{info} Intern.",
        )
        return grid

# - - - - - - GenerateOrdenSpherSocs- - - - - - - - - - - - - - - -
def GenerateOrdenSpherSocs(NSouce, grid, periodSoc, seed, rad0):  
    #NSoc=25+15+15
    hPml=10
    nTmp=10
    if (NSouce > grid.Nx-hPml-nTmp):
        print(f"Error: NSoc is too large with respect of the size of grid. Using NSoc = {grid.Nx-hPml-nTmp}")
        NSoc = grid.Nx-hPml -nTmp      

    print(f"Number of orden.sources = {NSouce}")
    random.seed(seed)
    dlt = 10
    minPos, maxPos = dlt, grid.Nx-dlt
    listRndX = random.sample(range(minPos, maxPos), NSouce)	#Returns a list of random numbers
    listRndY = random.sample(range(minPos, maxPos), NSouce)	#Returns a list of random numbers
    listRndZ = random.sample(range(minPos, maxPos), NSouce)	#Returns a list of random numbers
    #periodSoc=self._wlengthSoc/3e8
    for i in range(1,NSouce+1):
        i1=i-1
        if (listRndX[i1]==50 or listRndY[i1]==50 or listRndZ[i1]==49):
            listRndX[i1]=52
            listRndY[i1]=52 
            listRndZ[i1]=48

        sz2 = grid.Nx/2    

        posSocs2 = np.sqrt((sz2-listRndX[i1])**2+(sz2-listRndY[i1])**2)
        if (np.abs(posSocs2-rad0) <= 5):
            grid[listRndX[i1], listRndY[i1], listRndZ[i1]] = fdtd.PointSource(
                period = periodSoc, name="pntsoc"+str(listRndX[i1])+str(listRndY[i1])+str(listRndZ[i1])+"->"+str(i))
    return (grid,NSouce)     

# - - - - - - - CreatePML- - - - - - - - - - - - - - -
def CreatePML3D(grid, pmlWidth=10):
    # grid = np.copy(gridIn)
    grid[0:pmlWidth, :, :] = fdtd.PML(name="pml_xlow")
    grid[-pmlWidth:, :, :] = fdtd.PML(name="pml_xhigh")

    # y boundaries
    grid[:, 0:pmlWidth, :] = fdtd.PML(name="pml_ylow")
    grid[:, -pmlWidth:, :] = fdtd.PML(name="pml_yhigh")

    grid[:, :, 0:pmlWidth] = fdtd.PML(name="pml_zlow")
    grid[:, :, -pmlWidth:] = fdtd.PML(name="pml_zhigh")
    return grid
# - - - - - - - CreatePML2D- - - - - - - - - - - - - - -
def CreatePML2D(grid, pmlWidth=10):
    grid[0:pmlWidth, :, :] = fdtd.PML(name="pml_xlow")
    grid[-pmlWidth:, :, :] = fdtd.PML(name="pml_xhigh")
    grid[:, 0:pmlWidth, :] = fdtd.PML(name="pml_ylow")
    grid[:, -pmlWidth:, :] = fdtd.PML(name="pml_yhigh")
    return grid
# - - - - - - - PlotPopulForAllSocs- - - - - - - - - - - - - - -
def PlotPopulForAllSocs(
    nSocs: int,
    N0Sum_list,
    N1Sum_list,
    N2Sum_list,
    N3Sum_list,
    tAll,
    tIntern1,    
    fName,
    isShow,
):
        ColorPrintY("Entering to PlotPopulForAllSocs:")
        N0ListPlt = []
        N1ListPlt = []
        N2ListPlt = []
        N3ListPlt = []
        AllPlots = []
        for kNumPlot, kk in enumerate(range(nSocs)):
                # kk = 0 # odd j
                # kk = 1 # even j
                # #kk=35
                # kk = random.randint(0, nSocs)
                # import random
                # for _ in range(10):
                #     kk = random.randint(0, nSocs)	#Returns any random integer between 0 to nSocs-1.
                print(f"\nkkRandom={kk}/{nSocs}")

                for _ in range(max(tAll) + 0):  # len(tIntern1)/2)):
                    # print(f'm7={m7}', end='\r')
                    N0ListPlt.extend(N0Sum_list[kk])
                    N1ListPlt.extend(N1Sum_list[kk])
                    N2ListPlt.extend(N2Sum_list[kk])
                    N3ListPlt.extend(N3Sum_list[kk])

                    # P_axListPlt.extend(P_aXSum_list[kk]); P_ayListPlt.extend(P_aYSum_list[kk]); P_azListPlt.extend(P_aZSum_list[kk])
                    # i_axListPlt.extend(i_aXSum_list[kk]); i_ayListPlt.extend(i_aYSum_list[kk]); i_azListPlt.extend(i_aZSum_list[kk])
                    kk += nSocs
                # end for _ in range(max(tAll)
                    
                AllPlots.extend((N0ListPlt, N1ListPlt, N2ListPlt, N3ListPlt))
                ll3 = len(N3ListPlt)
                print(f"len(tIntern1){len(tIntern1)}, len(N3ListPlt){ll3}")
                tIntern1a = tIntern1[:ll3]
                NArrSum = ( #must be 1
                    np.array(N0ListPlt)
                    + np.array(N1ListPlt)
                    + np.array(N2ListPlt)
                    + np.array(N3ListPlt)
                )

                plt.plot( # plot N_i(t)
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
                    f"N0ListPlt... Population vs time, kNumPlot={kNumPlot}/{nSocs}",
                    fontsize=10,
                )
                plt.grid()
                plt.legend(["N0", "N1", "N2", "N3", "N"])
                fn = f"Popul_{fName}"
                filePath = ChangeFileName(fn)
                plt.savefig(filePath)
                print(f"Saved: {filePath}")
                if isShow == True:
                    plt.show()  # Populations N_i
                else:
                    plt.close()
                N0ListPlt = []
                N1ListPlt = []
                N2ListPlt = []
                N3ListPlt = []
                ColorPrintY("Leaving PlotPopulForAllSocs.")
        # end for kNumPlot, kk
        return AllPlots
# - - - - - - - PlotPolarisdForAllSocs- - - - - - - - - - - - - - -
def PlotPolarisdForAllSocs(
    nSocs: int,
    P_aXSum_list,
    P_aYSum_list,
    P_aZSum_list,
    tAll,
    tIntern1,    
    fName,
    isShow,
):
    ColorPrintY("Entering to PlotPolarisdForAllSocs:")
    P_axListPlt = []
    P_ayListPlt = []
    P_azListPlt = []
    AllPlots = []
    
    for kNumPlot, kk in enumerate(range(nSocs)):
        print(f"\nkk = {kk} from {nSocs}")

        for _ in range(max(tAll) + 0):  # len(tIntern1)/2)):
            P_axListPlt.extend(P_aXSum_list[kk])
            P_ayListPlt.extend(P_aYSum_list[kk])
            P_azListPlt.extend(P_aZSum_list[kk])
            kk += nSocs
        AllPlots.extend((P_axListPlt, P_ayListPlt, P_azListPlt))
        ll3 = len(P_axListPlt)
        tIntern1a = tIntern1[:ll3]

        pAbs = np.sqrt(
            np.array(P_axListPlt) ** 2
            + np.array(P_ayListPlt) ** 2
            + np.array(P_azListPlt) ** 2
        )

        p_absAverT = calcAverageArrayTime2(pAbs)
        
        print("Calc.calcAverageArrayTime2, please wait...")
                #p_absAverT = calcAverageArrayTime2(Pabs)
        print(f"At this wP --> {p_absAverT[-1]=:.3e}.")
        plt.plot(
            tIntern1a,
            P_axListPlt,
            tIntern1a,
            P_ayListPlt,
            tIntern1a,
            P_azListPlt,
            tIntern1a,
            pAbs,
            tIntern1a,
            p_absAverT
        )
        plt.xlabel("t [time]")
        plt.ylabel("Px, Py, Pz")
        plt.title(
            f"Polarization vs time, kNumPlot={kNumPlot}/{nSocs}",
            fontsize=10,
        )
        plt.grid()
        plt.legend(["Px", "Py", "Pz", "pAbs","p_absAverT"])
        #p_absAverT_aver += calcAverageArrayTime2(pAbs)
        fn = f"Polariz_{fName}"
        filePath = ChangeFileName(fn)
        plt.savefig(filePath)
        print(f"Saved: {filePath}")
        if isShow == True:
            plt.show()  # P
        else:
            plt.close()
        P_axListPlt = []
        P_ayListPlt = []
        P_azListPlt = []  # clear
        ColorPrintY("Leaving PlotPolarisdForAllSocs.")
    # --end for kk                
    return AllPlots
# - - - - - - - PlotPhotCurrForAllSocs- - - - - - - - - - - - - - -
def PlotPhotCurrForAllSocs(
    nSocs: int,
    i_aXSum_list, i_aYSum_list, i_aZSum_list,
    tAll, tIntern1, fName,isShow,
):
    ColorPrintY("Entering to PlotPhotCurrForAllSocs:")
    i_axListPlt = []
    i_ayListPlt = []
    i_azListPlt = []
    AllPlots = []
    
    for kNumPlot, kk in enumerate(range(nSocs)):
        print(f"\nkk = {kk} from {nSocs}")

        for _ in range(max(tAll) + 0):  # len(tIntern1)/2)):
            i_axListPlt.extend(i_aXSum_list[kk])
            i_ayListPlt.extend(i_aYSum_list[kk])
            i_azListPlt.extend(i_aZSum_list[kk])
            kk += nSocs
            
        AllPlots.extend((i_axListPlt, i_ayListPlt, i_azListPlt))
        ll3 = len(i_axListPlt)
        tIntern1a = tIntern1[:ll3]

        iAbs = np.sqrt(
            np.array(i_axListPlt) ** 2
            + np.array(i_ayListPlt) ** 2
            + np.array(i_azListPlt) ** 2
        )

        i_absAverT = calcAverageArrayTime2(iAbs)
        
        print("Calc.calcAverageArrayTime2, please wait...")
                #p_absAverT = calcAverageArrayTime2(Pabs)
        print(f"At this wP --> {i_absAverT[-1]=:.3e}.")
        plt.plot( #plot i=i_xyz(t) for one current soc.
            tIntern1a,
            i_axListPlt,
            tIntern1a,
            i_ayListPlt,
            tIntern1a,
            i_azListPlt,
            tIntern1a,
            iAbs,
            tIntern1a,
            i_absAverT
        )
        plt.xlabel("t [time]")
        plt.ylabel("ix, iy, iz")
        plt.title(
            f"iPhotCurr vs time, , kNumPlot={kNumPlot}/{nSocs}",
            fontsize=10,
        )
        plt.grid()
        plt.legend(["ix", "iy", "iz", "iAbs","i_absAverT"])
        #p_absAverT_aver += calcAverageArrayTime2(pAbs)
        fn = f"iPhotCurr_{fName}"
        filePath = ChangeFileName(fn)
        plt.savefig(filePath)
        print(f"Saved: {filePath}")
        if isShow == True:
            plt.show()  # P
        else:
            plt.close()

        if 1: # save data
            ffName = fn + f"_photCurr_{kNumPlot}_{nSocs}.dat"
            np.savetxt(ffName, i_azListPlt)

        i_axListPlt = []
        i_ayListPlt = []
        i_azListPlt = []  # clear
        ColorPrintY("Leaving PlotPhotCurrForAllSocs.")
        
    # --end for kk                
    return AllPlots
# - - - - - - - CalcAverPolarisdForAllSocs- - - - - - - - - - - - - - -
def CalcAverPolarisdForAllSocs(
    nSocs: int,
    P_aXSum_list,
    P_aYSum_list,
    P_aZSum_list,
    tAll,
    tIntern1    
):
    ColorPrintY("Entering to CalcAverPolarisdForAllSocs:")
    P_axListPlt = []
    P_ayListPlt = []
    P_azListPlt = []
    AllPlots = []
    p_absAverT_aver = 0
    for kNumPlot, kk in enumerate(range(nSocs)):
        print(f"\nkk = {kk} from {nSocs}")

        for _ in range(max(tAll) + 0):  # len(tIntern1)/2)):
            P_axListPlt.extend(P_aXSum_list[kk])
            P_ayListPlt.extend(P_aYSum_list[kk])
            P_azListPlt.extend(P_aZSum_list[kk])
            kk += nSocs
        #AllPlots.extend((P_axListPlt, P_ayListPlt, P_azListPlt))
        ll3 = len(P_axListPlt)
        tIntern1a = tIntern1[:ll3]

        pAbs = np.sqrt(
            np.array(P_axListPlt) ** 2
            + np.array(P_ayListPlt) ** 2
            + np.array(P_azListPlt) ** 2
        )
        # plt.plot(
        #     tIntern1a,
        #     P_axListPlt,
        #     tIntern1a,
        #     P_ayListPlt,
        #     tIntern1a,
        #     P_azListPlt,
        #     tIntern1a,
        #     pAbs,
        # )
        # plt.xlabel("t [time]")
        # plt.ylabel("Px, Py, Pz")
        # plt.title(
        #     f"Polarization vs time, , l={laserFact}, kNumPlot={kNumPlot}/{nSocs}",
        #     fontsize=12,
        # )
        # plt.grid()
        # plt.legend(["Px", "Py", "Pz", "pAbs"])
        p_absAverT_aver += calcAverageArrayTime2(pAbs)[-1]
        # fn = f"Polariz_{fName}"
        # filePath = ChangeFileName(fn)
        # plt.savefig(filePath)
        # print(f"Saved: {filePath}")
        # if isShow == True:
        #     plt.show()  # P
        # else:
        #     plt.close()
        # P_axListPlt = []
        # P_ayListPlt = []
        # P_azListPlt = []  # clear
        ColorPrintY("Leaving CalcAverPolarisdForAllSocs.")
    # --end for kk
        p_absAverT_aver /= nSocs
    return p_absAverT_aver
# - - - - - - - SaveArr3D- - - - - - - - - - - - - - -
def SaveArr3D(arr, info):
        digits = 5
        print("Entering SaveArr3D: " + "[" + info + "]")
        shape = arr.shape
        nSize = shape[0]
        print(f"{nSize}")
        arr_reshaped = arr.reshape(arr.shape[0], -1)

        fName = f"d({digits})En{nSize}_{info}.dat"
        print(f"Saving file: {fName}")
        np.savetxt(fName, arr_reshaped, fmt=f"%.{digits}e")
        print("Done.")


# - - - - - - - - - - - - MainReadMatFromMLab - - - - - - -
def MainReadMatFromMLab(fNameMatlabMat):
        # https://stackoverflow.com/questions/874461/read-mat-files-in-python
        print("\n - - - - - MainClass: MainReadMatFromMLab - - - - - - -")
        # fNameMatlabMat = 'Vortex1.mat' #'Vortex1.mat'
        # fNameMatlabMat = 'Vortex2_mu0.15_th2_Lx30_Nx64.mat'
        my_file = Path(fNameMatlabMat)
        if my_file.is_file():
                uu = _extracted_from_MainReadMatFromMLab_9(fNameMatlabMat)
                        # f = h5py.File(fNameMatlabMat,'r')
                        # f = h5py.File('c:\!MyProgr\Python\MyPythonMvsCode\Pde\BGN\Gui\C\Vortex1.mat','r')
                        # f = h5py.File(fNameMatlabMat,'r')
                        # data = f.get('data/variable1')
                        # data = np.array(data) # For converting to a NumPy array
        else:
                print(f"Not found file: {fNameMatlabMat}")
        print("\n MainReadMatFromMLab.\n\n")
        return uu


# TODO Rename this here and in `MainReadMatFromMLab`
def _extracted_from_MainReadMatFromMLab_9(fNameMatlabMat):
        # file exists
        print("\nFound file: " + fNameMatlabMat)
        mat = scipy.io.loadmat(fNameMatlabMat)
        print("lambda=", mat["lambda"])
        result = np.array(mat["u"])
                # print('uu[0,0]=', uu[0,0])
        print("size u =", result.shape)
        print("mu =", mat["mu"])
        print("mm =", mat["mmTh"])
        # print('mm =', mat['mm'])
        print("aamp =", mat["aamp"])
        print("Nx =", mat["Nx"])
        print("Lx =", mat["Lx"])
        return result


# end [MainReadMatFromMLab]
