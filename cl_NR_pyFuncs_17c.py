import itertools
import math
import numpy as np

import asyncio
import time

# - - - - - timerBgn- - - - - - - - - - - - - - - - - - - - - - - -
def timerBgn(start, end):
    hours, rem = divmod(end - start, 3600)
    minutes, seconds = divmod(rem, 60)
    return "{:0>2}:{:0>2}:{:05.2f}".format(int(hours), int(minutes), seconds)
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
async def task_coroutine3(Func, x, y, iorder, temper, path):                
        res = Func(x, y, iorder, temper, path)        
        #print(f'\t -->>> executing the task {temper=:.3}, {path=:.3}', end='\r') #{w=:.3e} ') 
        return res       
        #await asyncio.sleep(1)
# - - - - - - - - - - - - - - - 
async def mainAsync3(func, x, y, iorder, path, temps):    
        #print('\t ---> main coroutine started') 
        #nCicle=10
        nCicle=len(temps)
        # temps = np.random.rand(nCicle)    
        # temps[0] = temper 
        #temps = temper     
        # #def task_coroutine3(Func, x, y, iorder, temper, path):  
        tasks = [asyncio.create_task(task_coroutine3(func, x, y, iorder, temps[i], path)) 
                     for i in range(nCicle)]                        
        pp=[]
        for task in tasks:
            pp.append(await asyncio.gather(task))
                
        #print('Done mainAsync.')
        return pp     
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
async def task_coroutine3_3D(Func3D, x, y, z, iorder, temper, path):                
        res = Func3D(x, y, z, iorder, temper, path)        
        #print(f'\t -->>> executing the task {temper=:.3}, {path=:.3}', end='\r') #{w=:.3e} ') 
        return res       
        #await asyncio.sleep(1)
# - - - - - - - - - - - - - - - 
async def mainAsync3_3D(func, x, y, z, iorder, path, temps):    
        #print('\t ---> main coroutine started') 
        #nCicle=10
        nCicle=len(temps)
        # temps = np.random.rand(nCicle)    
        # temps[0] = temper 
        #temps = temper     
        # #def task_coroutine3(Func, x, y, iorder, temper, path):  
        tasks = [asyncio.create_task(task_coroutine3_3D(func, x, y, z, iorder, temps[i], path)) 
                     for i in range(nCicle)]                        
        pp=[]
        for task in tasks:
            pp.append(await asyncio.gather(task))
                
        #print('Done mainAsync.')
        return pp     

# - - - - - - - - - - - - - - - - - - -
class RefObject:
    def __init__(self, ref_arg):
        self.arg_value = ref_arg
# - - - - - - - - - - - - - - - - - - -
class NR_Tsp(object):
    def __init__(self, N, penal0=0, seed = 1, x0PenaltyList = None, y0PenaltyList= None, z0PenaltyList= None, r0PenaltyList= None
                 , temperInit=0.1, isSphere=True, hCyl=1, refrInd = 0.0  ):
        
        self.seed = seed
        np.random.seed(seed)
        
        self.N = N #len(coords)
        
        self.penal0 = penal0
        self.hCyl = hCyl
        self.temperInit = temperInit
        self.x0PenaltyList = x0PenaltyList
        self.y0PenaltyList = y0PenaltyList
        self.z0PenaltyList = z0PenaltyList
        self.r0PenaltyList = r0PenaltyList
        self.mu1a = [[0 for _ in range(len(x0PenaltyList))] for _ in range(len(y0PenaltyList))]
        self.mu2a = [[0 for _ in range(len(x0PenaltyList))] for _ in range(len(y0PenaltyList))]

        if (z0PenaltyList != None):
            self.mu1a = [[[0 for _ in range(len(x0PenaltyList))] for _ in range(len(y0PenaltyList))] for _ in range(len(z0PenaltyList))]
            self.mu2a = [[[0 for _ in range(len(x0PenaltyList))] for _ in range(len(y0PenaltyList))] for _ in range(len(z0PenaltyList))]
            
        self.isSphere = isSphere
        self.anneal_n = self.Vec_INT(6)
        self.ampNoise = 0.0 #ampNoise  
# - - - - - - - - reverse- - - - - - - - - - - - - - - -
    def reverse(self,iorder, n):
        
        ncity = len(iorder) #.size()
    #C++ TO PYTHON CONVERTER TODO TASK: C++ to Python Converter cannot determine whether both operands of this division are integer types - if they are then you should change 'lhs / rhs' to 'math.trunc(lhs / float(rhs))':
        nn = (1+(math.fmod((n[1]-n[0]+ncity), ncity)))/2
        nn = int(nn)
        for j in range( nn):
            k = math.fmod((n[0]+j), ncity)
            l = math.fmod((n[1]-j+ncity), ncity)
            k = int(k)
            l = int(l)
            itmp = iorder[k]
            iorder[k]=iorder[l]
            iorder[l]=itmp
# - - - - - - - revcst- - - - - - - - - - - - - - - - -
    def revcst(self,x, y, iorder, n, penal0):
        # j = None
        # ii = None
        # de = DP()
        xx = self.Vec_DP(4)
        yy = self.Vec_DP(4)
        # xx = []
        # yy = []

        ncity = len(x) #.size()
        n[2]=math.fmod((n[0]+ncity-1), ncity)
        n[3]=math.fmod((n[1]+1), ncity)
        n[1] = int(n[1]); n[2] = int(n[2]); n[3] = int(n[3])
        for j in range( 4):
            ii = iorder[n[j]]
            xx[j]=x[ii]
            yy[j]=y[ii]
    #C++ TO PYTHON CONVERTER TODO TASK: The following line was determined to be a copy assignment (rather than a reference assignment) - this should be verified and a 'copy_from' method should be created:
    #ORIGINAL LINE: 
        de = -self.alen2D(xx[0],xx[2],yy[0],yy[2], penal0);
        #de.copy_from(-alen2D(xx[0], xx[2], yy[0], yy[2]))
        de -= self.alen2D(xx[1], xx[3], yy[1], yy[3], penal0)
        de += self.alen2D(xx[0], xx[3], yy[0], yy[3], penal0)
        de += self.alen2D(xx[1], xx[2], yy[1], yy[2], penal0)
        return de #self.DP(de)
# - - - - - - - revcst3D- - - - - - - - - - - - - - - - -
    def revcst3D(self,x, y, z, iorder, n, penal0):
        # j = None
        # ii = None
        # de = DP()
        xx = self.Vec_DP(4)
        yy = self.Vec_DP(4)
        zz = self.Vec_DP(4)

        ncity = len(x) #.size()
        n[2]=math.fmod((n[0]+ncity-1), ncity)
        n[3]=math.fmod((n[1]+1), ncity)
        n[1] = int(n[1]); n[2] = int(n[2]); n[3] = int(n[3])
        for j in range( 4):
            ii = iorder[n[j]]
            xx[j]=x[ii]
            yy[j]=y[ii]
            zz[j]=z[ii]
    #C++ TO PYTHON CONVERTER TODO TASK: The following line was determined to be a copy assignment (rather than a reference assignment) - this should be verified and a 'copy_from' method should be created:
    #ORIGINAL LINE: 
        de = -self.alen3D(xx[0],xx[2],yy[0],yy[2],zz[0],zz[2], penal0);
        #de.copy_from(-alen2D(xx[0], xx[2], yy[0], yy[2]))
        de -= self.alen3D(xx[1], xx[3], yy[1], yy[3],zz[1],zz[3], penal0)
        de += self.alen3D(xx[0], xx[3], yy[0], yy[3],zz[0],zz[3], penal0)
        de += self.alen3D(xx[1], xx[2], yy[1], yy[2],zz[1],zz[2], penal0)
        return de
# - - - - - - - trnspt- - - - - - - - - - - - - - - - -
    def trnspt(self,iorder, n): #void trnspt(ref int[] iOrder, int[] n)
        # m1 = None
        # m2 = None
        # m3 = None
        # nn = None
        # j = None
        # jj = None

        ncity = len(iorder)
        jorder = self.Vec_INT(ncity)
        m1 = math.fmod((n[1]-n[0]+ncity), ncity)
        m2 = math.fmod((n[4]-n[3]+ncity), ncity)
        m3 = math.fmod((n[2]-n[5]+ncity), ncity)
        nn = 0
        m1 = int(m1) #bgn
        m2 = int(m2)
        m3 = int(m3)
        for j in range( m1 + 1):
            jj = math.fmod((j+n[0]), ncity)
            jj = int(jj) #bgn
    #C++ TO PYTHON CONVERTER WARNING: An assignment within expression was extracted from the following statement:
    #ORIGINAL LINE: jorder[nn++]=iorder[jj];
            jorder[nn]=iorder[jj]
            nn += 1
        for j in range( m2 + 1):
            jj = math.fmod((j+n[3]), ncity)
            jj=int(jj)
    #C++ TO PYTHON CONVERTER WARNING: An assignment within expression was extracted from the following statement:
    #ORIGINAL LINE: jorder[nn++]=iorder[jj];
            jorder[nn]=iorder[jj]
            nn += 1
        for j in range( m3 + 1):
            jj = math.fmod((j+n[5]), ncity)
            jj=int(jj)
    #C++ TO PYTHON CONVERTER WARNING: An assignment within expression was extracted from the following statement:
    #ORIGINAL LINE: jorder[nn++]=iorder[jj];
            jorder[nn]=iorder[jj]
            nn += 1
        for j in range( ncity):
            iorder[j]=jorder[j]
# - - - - - - - metrop- - - - - - - - - - - - - - - - -
    def metrop(self,de, temper):        
        return de < 0.0 or np.random.rand() < math.exp(-de/temper)
    # - - - - - irbit1- - - - - - - - - - - - - -
    def irbit1(self,iseed): #int irbit1(!ref! uint iseed)
        newbit = int(((iseed.arg_value >> 17) & 1) ^ ((iseed.arg_value >> 4) & 1) ^ ((iseed.arg_value >> 1) & 1) ^ (iseed.arg_value & 1))
        iseed.arg_value = int((iseed.arg_value << 1) | newbit)
        return newbit
    # - - - - - trncst- - - - - - - - - - - - - -
    def trncst(self,x, y, iorder, n, penal0): # change arra n!   
        xx = self.Vec_DP(6)
        yy = self.Vec_DP(6)

        ncity = len(x)
        n[3]=math.fmod((n[2]+1), ncity)
        n[4]=math.fmod((n[0]+ncity-1), ncity)
        n[5]=math.fmod((n[1]+1), ncity)
        for j in range(6):
            ii = iorder[n[j]]
            # ii = iorder[abs(n[j])] #bgn
            xx[j]=x[ii]
            yy[j]=y[ii]

        de = -self.alen2D(xx[1], xx[5], yy[1], yy[5], penal0)
        de -= self.alen2D(xx[0], xx[4], yy[0], yy[4], penal0)
        de -= self.alen2D(xx[2], xx[3], yy[2], yy[3], penal0)
        de += self.alen2D(xx[0], xx[2], yy[0], yy[2], penal0)
        de += self.alen2D(xx[1], xx[3], yy[1], yy[3], penal0)
        de += self.alen2D(xx[4], xx[5], yy[4], yy[5], penal0)
        return de 
    # - - - - - trncst3D- - - - - - - - - - - - - -
    def trncst3D(self,x, y, z, iorder, n, penal0):    
        xx = self.Vec_DP(6)
        yy = self.Vec_DP(6)
        zz = self.Vec_DP(6)

        ncity = len(x) 
        n[3]=math.fmod((n[2]+1), ncity)
        n[4]=math.fmod((n[0]+ncity-1), ncity)
        n[5]=math.fmod((n[1]+1), ncity)
        for j in range( 6):
            ii = iorder[n[j]]        
            xx[j]=x[ii]
            yy[j]=y[ii]
            zz[j]=z[ii]

        de = -self.alen3D(xx[1], xx[5], yy[1], yy[5], zz[1], zz[5], penal0)
        de -= self.alen3D(xx[0], xx[4], yy[0], yy[4], zz[0], zz[4], penal0)
        de -= self.alen3D(xx[2], xx[3], yy[2], yy[3], zz[2], zz[3], penal0)
        de += self.alen3D(xx[0], xx[2], yy[0], yy[2], zz[0], zz[2], penal0)
        de += self.alen3D(xx[1], xx[3], yy[1], yy[3], zz[1], zz[3], penal0)
        de += self.alen3D(xx[4], xx[5], yy[4], yy[5], zz[4], zz[5], penal0)
        return de 
# - - - - - - - Vec_INT- - - - - - - - - - - -
    def Vec_INT(self,n):
        return np.zeros(n,dtype=int)
    # - - - - - Vec_DP- - - - - - - - - - - - - -
    def Vec_DP(self,n):
        return np.zeros(n)
    # - - - - - - - - - - - - - - - - - - -
    def alen2D(self,a, b, c, d, penal0):        
        dist2D = math.sqrt((b - a) * (b - a) + (d - c) * (d - c))
        penalty = 0        

        x0 = self.x0PenaltyList
        y0 = self.y0PenaltyList
        r0 = self.r0PenaltyList                                    

        for ii, jj in itertools.product(range(len(x0)), range(len(y0))):
            #https://site.ada.edu.az/~medv/acm/Docs%20e-olimp/Volume%2032/3171.htm
            #return (x - p.x)*(x - p.x) + (y - p.y)*(y - p.y) <= r * r;
            b1 = (x0[ii] - a)**2 + (y0[jj] - c)**2 <= r0[0] **2
            b2 = (x0[ii] - b)**2 + (y0[jj] - d)**2 <= r0[0] **2        

            self.mu1a[ii][jj] = 1 if b1 > 0 else -1
            self.mu2a[ii][jj] = 1 if b2 > 0 else -1
            penalty += penal0 * (self.mu1a[ii][jj] - self.mu2a[ii][jj]) ** 2    

        return dist2D + penalty #alen2D
    # - - - - - - - - - - - - - - - - - - -
    def alenExt(self,a, b, c, d, penal0, G00, G01, G10, G11):        
        #res = math.sqrt((b - a) * (b - a) + (d - c) * (d - c))
        res2 = G00*(b - a) * (b - a) + G01*(b - a) * (d - c) + G10*(b - a) * (d - c) + G11*(d - c) * (d - c)
        res = math.sqrt(res2)
        penalty = 0
        x0 = 0.5
        mu1 = 1 if (a - x0) > 0 else -1
        mu2 = 1 if (b - x0) > 0 else -1
        penalty = penal0 * (mu1 - mu2) * (mu1 - mu2)
        return res + penalty #alen2D
    # - - - - - - - - alen3D- - - - - - - - - - -
    def alen3D(self,a, b, c, d, e, f, penal0):        
        res = math.sqrt((b - a) ** 2 + (d - c) ** 2 + (f - e) ** 2)
        penalty = 0
        # x0 = 0.5
        # mu1 = 1 if (a - x0) > 0 else -1
        # mu2 = 1 if (b - x0) > 0 else -1    
        # penalty = penal0 * (mu1 - mu2) * (mu1 - mu2)

        x0 = self.x0PenaltyList
        y0 = self.y0PenaltyList
        z0 = self.z0PenaltyList
        r0 = self.r0PenaltyList                                    

        if self.isSphere == True: # spheres
            for ii, jj, kk in itertools.product(range(len(x0)), range(len(y0)), range(len(z0))):
                #https://site.ada.edu.az/~medv/acm/Docs%20e-olimp/Volume%2032/3171.htm
                #return (x - p.x)*(x - p.x) + (y - p.y)*(y - p.y) <= r * r;
                b1 = (x0[ii] - a)**2 + (y0[jj] - c)**2 + (z0[kk] - e)**2 <= r0[0] **2
                b2 = (x0[ii] - b)**2 + (y0[jj] - d)**2 + (z0[kk] - f)**2 <= r0[0] **2        
                #b3 = (x0[ii] - b)**2 + (y0[jj] - d)**2 + (z0[kk] - f)**2 <= r0[0] **2        

                self.mu1a[ii][jj][kk] = 1 if b1 > 0 else -1
                self.mu2a[ii][jj][kk] = 1 if b2 > 0 else -1
                penalty += penal0 * (self.mu1a[ii][jj][kk] - self.mu2a[ii][jj][kk]) ** 2    
        else: # cyls
            hCyl = self.hCyl
            for ii, jj, kk in itertools.product(range(len(x0)), range(len(y0)), range(len(z0))):
                z0[kk] = hCyl
                #https://site.ada.edu.az/~medv/acm/Docs%20e-olimp/Volume%2032/3171.htm
                #return (x - p.x)*(x - p.x) + (y - p.y)*(y - p.y) <= r * r;
                b1 = (x0[ii] - a)**2 + (y0[jj] - c)**2 <= r0[0] **2 and e <z0[kk] #< e
                b2 = (x0[ii] - b)**2 + (y0[jj] - d)**2 <= r0[0] **2 and f< z0[kk] #< f       

                self.mu1a[ii][jj] = 1 if b1 > 0 else -1
                self.mu2a[ii][jj] = 1 if b2 > 0 else -1
                penalty += penal0 * (self.mu1a[ii][jj] - self.mu2a[ii][jj]) ** 2    


        return res + penalty 
    # - - - - - - - - calcNOver_acyncio- - - - - - - - - - -    
    def calcNOver_acyncio(self, x, y, iorder, temper, path):  
            ncity = self.N 
            nover = 100 * ncity  #Maximum number of paths tried at any temperature.
            nlimit = 10 * ncity #Maximum number of successful path changes before continuing.
            #path = 0.0
            #temper = 0.5   
            iseed = 111 #??
            pp0=self.penal0
            nsucc=0
            np.random.seed(self.seed)
            for _ in range( nover):
                condition = True
                while condition:  
                    tmp71 =  np.random.rand()             
                    self.anneal_n[0] = int((ncity * np.random.rand())) #Choose beginning of segment
                    self.anneal_n[1] = int(((ncity - 1) * np.random.rand())) #..and.. end of segment.

                    if self.anneal_n[1] >= self.anneal_n[0]:
                        self.anneal_n[1] += 1
                    nn = math.fmod((self.anneal_n[0] - self.anneal_n[1] + ncity - 1), ncity) #nn is the number of cities not on the segment
                    condition = nn < 2
                #while condition
                    
                temp_ref_iseed = RefObject(iseed) 
                idec = self.irbit1(temp_ref_iseed) #iseed is changed
                #Decide whether to do a segment reversal or transport.
                iseed = temp_ref_iseed.arg_value
                if idec == 0:        #Do a transport        
                    self.anneal_n[2] = (
                        self.anneal_n[1] + int((abs(nn - 1) * np.random.rand())) + 1 
                    )

                    self.anneal_n[2] = math.fmod(self.anneal_n[2], ncity)
                    de = self.trncst(x, y, iorder, self.anneal_n, pp0) #Calculate cost, change iorder!
                    ans = self.metrop(de, temper) != 0 #Consult the oracle.
                    if ans:
                        nsucc += 1
                        path += de
                        self.trnspt(iorder, self.anneal_n) #Carry out the transport.
                else: #Do a path reversal.
                    de = self.revcst(x, y, iorder, self.anneal_n, pp0) #Calculate cost.
                    ans = self.metrop(de, temper) != 0 #Consult the oracle.
                    if ans:
                        nsucc += 1
                        path += de
                        self.reverse(iorder, self.anneal_n) #Carry out the reversal.
                if nsucc >= nlimit: #Finish early if we have enough successful changes
                    break
                #print(f"T = {temper:<12.6f} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\r")
            
            # for _ in range( nover): 
            return temper, path, nsucc
    # - - - - - - - - calcNOver_acyncio_3D- - - - - - - - - - -    
    def calcNOver_acyncio_3D(self, x, y, z, iorder, temper, path):  
            ncity = self.N 
            nover = 100 * ncity  #Maximum number of paths tried at any temperature.
            nlimit = 10 * ncity #Maximum number of successful path changes before continuing.
            #path = 0.0
            #temper = 0.5   
            iseed = 111 #??
            pp0=self.penal0
            nsucc=0
            np.random.seed(self.seed)
            for _ in range( nover):
                condition = True
                while condition:  
                    tmp71 =  np.random.rand()             
                    self.anneal_n[0] = int((ncity * np.random.rand())) #Choose beginning of segment
                    self.anneal_n[1] = int(((ncity - 1) * np.random.rand())) #..and.. end of segment.

                    if self.anneal_n[1] >= self.anneal_n[0]:
                        self.anneal_n[1] += 1
                    nn = math.fmod((self.anneal_n[0] - self.anneal_n[1] + ncity - 1), ncity) #nn is the number of cities not on the segment
                    condition = nn < 2
                #while condition
                    
                temp_ref_iseed = RefObject(iseed) 
                idec = self.irbit1(temp_ref_iseed) #iseed is changed
                #Decide whether to do a segment reversal or transport.
                iseed = temp_ref_iseed.arg_value
                if idec == 0:        #Do a transport        
                    self.anneal_n[2] = (
                        self.anneal_n[1] + int((abs(nn - 1) * np.random.rand())) + 1 
                    )

                    self.anneal_n[2] = math.fmod(self.anneal_n[2], ncity)
                    de = self.trncst(x, y, iorder, self.anneal_n, pp0) #Calculate cost, change iorder!
                    ans = self.metrop(de, temper) != 0 #Consult the oracle.
                    if ans:
                        nsucc += 1
                        path += de
                        self.trnspt(iorder, self.anneal_n) #Carry out the transport.
                else: #Do a path reversal.
                    de = self.revcst(x, y, iorder, self.anneal_n, pp0) #Calculate cost.
                    ans = self.metrop(de, temper) != 0 #Consult the oracle.
                    if ans:
                        nsucc += 1
                        path += de
                        self.reverse(iorder, self.anneal_n) #Carry out the reversal.
                if nsucc >= nlimit: #Finish early if we have enough successful changes
                    break
                #print(f"T = {temper:<12.6f} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\r")
            
            # for _ in range( nover): 
            return temper, path, nsucc
    
    # - - - - - - anneal2D_acyncio- - - - - - - - - - - - -
    def anneal2D_acyncio(self, x, y, iorder, seed = 5, penal0 = 0, penalXY=None): #anneal3D(double[] x, double[] y,  ref int[] iOrder)        
        print('Entering anneal2D_acyncio...')
        TFACTR = 0.9
        np.random.seed(seed)
        ncity = self.N
        nover = 100 * ncity  #Maximum number of paths tried at any temperature.
        nlimit = 10 * ncity #Maximum number of successful path changes before continuing.
        path = 0.0
        temper = 0.9
        #tmp7a = np.random.uniform(0.9,0.91,1)
        i = 0
        pp0 = penal0
        while i < ncity - 1: #Calculate initial path length
            i1 = iorder[i]
            i2 = iorder[i + 1]

            path += self.alen2D(x[i1], x[i2], y[i1], y[i2], pp0)
            i += 1

        i1 = iorder[ncity - 1] #Close the loop by tying path ends together.
        i2 = iorder[0]
        path += self.alen2D(x[i1], x[i2], y[i1], y[i2], pp0)

        #iseed = 111
        nCicle = 1+0  
        for _ in range(100): #Try up to 100 temperature steps.        
            nsucc = 0    
            list_temp, list_path, list_nsucc = [],[],[]
               
            #temps = np.random.rand(nCicle)    
            temps = np.random.uniform(0.9, 0.91, nCicle)
            
            temps[0] *= temper*self.temperInit 
            #temps[0] = temper*0.1
            # temps[1] = temper*.95       
            # temps[2] = temper*0.0915       
            res = asyncio.run(mainAsync3(self.calcNOver_acyncio, x=x, y=y, iorder=iorder, path=path, temps = temps)) # execute all
            res = np.array(res)
            temper, path, nsucc = res[0][0]
            #print(res)
            t0 = time.time()
            start_time = time.time()
            Shp = res.shape
            #for k in range(nover): # https://www.educative.io/answers/how-to-create-an-asyncio-task
            for k in range(Shp[0]): # https://www.educative.io/answers/how-to-create-an-asyncio-task                    
                temper, path, nsucc = res[k][0]
                list_temp.append(temper)
                list_path.append(path)
                list_nsucc.append(nsucc)                   

            t1 = time.time()

            #print(f"asyncio: Execution time {t1 - t0:.2} s")
            # print(f"\t-- Time of calculations (asyncio): {time.time() - start_time:.2} seconds ---")
            # print(f"Total time: {timerBgn(t0, t1)}")

            #print(f"\nT = {temper:<12.6f} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\n")
            print(f"T = {temper:<12.6g} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\r")

            temper *= TFACTR #Annealing schedule

            if nsucc == 0: #If no success, we are done.
                print('\nLeaving anneal2D_acyncio.\n\n')
                return path
        #for _ in range(100):
# - - - - - - anneal3D_acyncio- - - - - - - - - - - - -
    def anneal3D_acyncio(self, x, y, z, iorder, seed = 5, penal0 = 0, penalXY=None): #anneal3D(double[] x, double[] y,  ref int[] iOrder)        
        print('Entering anneal3_acyncio...')
        TFACTR = 0.9
        np.random.seed(seed)
        ncity = self.N
        nover = 100 * ncity  #Maximum number of paths tried at any temperature.
        nlimit = 10 * ncity #Maximum number of successful path changes before continuing.
        path = 0.0
        temper = 0.9
        #tmp7a = np.random.uniform(0.9,0.91,1)
        i = 0
        pp0 = penal0
        while i < ncity - 1: #Calculate initial path length
            i1 = iorder[i]
            i2 = iorder[i + 1]

            path += self.alen3D(x[i1], x[i2], y[i1], y[i2], z[i1], z[i2], pp0)
            i += 1

        i1 = iorder[ncity - 1] #Close the loop by tying path ends together.
        i2 = iorder[0]
        path += self.alen3D(x[i1], x[i2], y[i1], y[i2], z[i1], z[i2], pp0)

        #iseed = 111
        nCicle = 1+0  
        for _ in range(100): #Try up to 100 temperature steps.        
            nsucc = 0    
            list_temp, list_path, list_nsucc = [],[],[]
               
            #temps = np.random.rand(nCicle)    
            temps = np.random.uniform(0.9, 0.91, nCicle)
            
            temps[0] *= temper*self.temperInit 
            #temps[0] = temper*0.1
            # temps[1] = temper*.95       
            # temps[2] = temper*0.0915       
            res = asyncio.run(mainAsync3_3D(self.calcNOver_acyncio_3D, x=x, y=y, z=z, iorder=iorder, path=path, temps = temps)) # execute all
            res = np.array(res)
            temper, path, nsucc = res[0][0]
            #print(res)
            t0 = time.time()
            start_time = time.time()
            Shp = res.shape
            #for k in range(nover): # https://www.educative.io/answers/how-to-create-an-asyncio-task
            for k in range(Shp[0]): # https://www.educative.io/answers/how-to-create-an-asyncio-task                    
                temper, path, nsucc = res[k][0]
                list_temp.append(temper)
                list_path.append(path)
                list_nsucc.append(nsucc)                   

            t1 = time.time()

            #print(f"asyncio: Execution time {t1 - t0:.2} s")
            # print(f"\t-- Time of calculations (asyncio): {time.time() - start_time:.2} seconds ---")
            # print(f"Total time: {timerBgn(t0, t1)}")

            #print(f"\nT = {temper:<12.6f} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\n")
            print(f"T = {temper:<12.6g} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\r")

            temper *= TFACTR #Annealing schedule

            if nsucc == 0: #If no success, we are done.
                print('\nLeaving anneal3D_acyncio.\n\n')
                return path
        #for _ in range(100):

# - - - - - - anneal2D- - - - - - - - - - - - -
    def anneal2D(self,x, y, iorder, seed = 5, penal0 = 0, penalXY=None): #anneal3D(double[] x, double[] y,  ref int[] iOrder)
        # sourcery skip: low-code-quality
        print('Entering anneal2D...')
        TFACTR = 0.9
        np.random.seed(seed)
        ncity = len(x)
        nover = 100 * ncity  #Maximum number of paths tried at any temperature.
        nlimit = 10 * ncity #Maximum number of successful path changes before continuing.
        path = 0.0
        temper = 0.5
        temper *= self.temperInit
        i = 0        
        pp0=penal0
        while i < ncity - 1: #Calculate initial path length
            i1 = iorder[i]
            i2 = iorder[i + 1]
            
            path += self.alen2D(x[i1], x[i2], y[i1], y[i2], pp0)
            i += 1

        i1 = iorder[ncity - 1] #Close the loop by tying path ends together.
        i2 = iorder[0]
        path += self.alen2D(x[i1], x[i2], y[i1], y[i2], pp0)

        iseed = 111
        for _ in range(100): #Try up to 100 temperature steps.        
            nsucc = 0
            
            for _ in range( nover):
                condition = True
                while condition:                
                    self.anneal_n[0] = int((ncity * np.random.rand())) #Choose beginning of segment
                    self.anneal_n[1] = int(((ncity - 1) * np.random.rand())) #..and.. end of segment.

                    if self.anneal_n[1] >= self.anneal_n[0]:
                        self.anneal_n[1] += 1
                    nn = math.fmod((self.anneal_n[0] - self.anneal_n[1] + ncity - 1), ncity) #nn is the number of cities not on the segment
                    condition = nn < 2
                #while condition
                    
                temp_ref_iseed = RefObject(iseed)
                idec = self.irbit1(temp_ref_iseed)
                #Decide whether to do a segment reversal or transport.
                iseed = temp_ref_iseed.arg_value
                if idec == 0:        #Do a transport        
                    self.anneal_n[2] = (
                        self.anneal_n[1] + int((abs(nn - 1) * np.random.rand())) + 1 
                    )

                    self.anneal_n[2] = math.fmod(self.anneal_n[2], ncity)
                    de = self.trncst(x, y, iorder, self.anneal_n, pp0) #Calculate cost, change iorder!
                    ans = self.metrop((de), (temper)) != 0 #Consult the oracle.
                    if ans:
                        nsucc += 1
                        path += de
                        self.trnspt(iorder, self.anneal_n) #Carry out the transport.
                else: #Do a path reversal.
                    de = self.revcst(x, y, iorder, self.anneal_n, pp0) #Calculate cost.
                    ans = self.metrop((de), (temper)) != 0 #Consult the oracle.
                    if ans:
                        nsucc += 1
                        path += de
                        self.reverse(iorder, self.anneal_n) #Carry out the reversal.
                if nsucc >= nlimit: #Finish early if we have enough successful changes
                    break
            # for _ in range( nover): 
              

            print(f"T = {temper:<12.6g} Path Length = {path:<12.6f} Successful Moves: {nsucc}", end="\r")

            temper *= TFACTR #Annealing schedule

            if nsucc == 0: #If no success, we are done.
                print('\nLeaving anneal2D.\n\n')
                return path
        #for _ in range(100):
    # - - - - - - - anneal3D - - - - - - - - - - - - - -
    def anneal3D(self,x, y, z, iorder, seed = 5, penal0 = 0): 
        # sourcery skip: low-code-quality
        print('Entering anneal3D...')
        TFACTR = 0.9
        np.random.seed(seed)
        ncity = len(x)
        nover = 100 * ncity #Maximum number of paths tried at any temperature
        nlimit = 10 * ncity #Maximum number of successful path changes before continuing.
        path = 0.0
        temper = 0.5*self.temperInit
        i = 0
        while i < ncity - 1: #Calculate initial path length
            i1 = iorder[i]
            i2 = iorder[i + 1]
            path += self.alen3D(x[i1], x[i2], y[i1], y[i2], z[i1], z[i2], penal0)
            i += 1

        i1 = iorder[ncity - 1] #Close the loop by tying path ends together.
        i2 = iorder[0]
        path += self.alen3D(x[i1], x[i2], y[i1], y[i2], z[i1], z[i2], penal0)
        iseed = 111
        for i in range( 100): #Try up to 100 temperature steps
            nsucc = 0
            for _ in range(nover):
                condition = True
                while condition:                
                    self.anneal_n[0] = int((ncity * np.random.rand())) #ran3(temp_ref_idum)))
                    self.anneal_n[1] = int(((ncity - 1) * np.random.rand())) #ran3(temp_ref_idum2)))
                    if self.anneal_n[1] >= self.anneal_n[0]:
                        self.anneal_n[1] += 1
                    nn = math.fmod((self.anneal_n[0] - self.anneal_n[1] + ncity - 1), ncity) #nn is the number of cities not on the segment
                    condition = nn < 2
                temp_ref_iseed = RefObject(iseed)
                idec = self.irbit1(temp_ref_iseed) #Decide whether to do a segment reversal or transport.
                iseed = temp_ref_iseed.arg_value
                #idec = irbit1(iseed)
                if idec == 0:  #Do a transport.  
                    self.anneal_n[2] = (
                        self.anneal_n[1] + int((abs(nn - 1) * np.random.rand())) + 1 #ran3(temp_ref_idum3))) + 1
                    )

                    self.anneal_n[2] = math.fmod(self.anneal_n[2], ncity)
                    de = self.trncst3D(x, y, z, iorder, self.anneal_n, penal0)
                    #double TransportCost(double[] x, double[] y, double[] z, int[] iOrder, ref int[] n)
                    ans = self.metrop((de), (temper)) != 0
                    if ans:
                        nsucc += 1
                        path += de
                        self.trnspt(iorder, self.anneal_n) #Carry out the transport
                else:
                    de = self.revcst3D(x, y, z, iorder, self.anneal_n, penal0) #Calculate cost.
                    ans = self.metrop((de), (temper)) != 0 #Consult the oracle
                    if ans:
                        nsucc += 1
                        path += de
                        self.reverse(iorder, self.anneal_n) #Carry out the reversal
                if nsucc >= nlimit: #Finish early if we have enough successful changes
                    #print(f"{nsucc=} >= {nlimit=}")
                    break

            print(f"T = {temper:<10.3f} Path Length = {path:<10.3f}  {nsucc=}", end="\r")

            temper *= TFACTR #Annealing schedule

            if nsucc == 0:
                print(f'\n{i=}, {nsucc=}. Leaving anneal3D.\n') #If no success, we are done
                return path
# - - - - - - - - - - - - - - - - - - -
class NR_Amebsa(object):
    def __init__(self, N, penal0=0, seed = 1, x0PenaltyList = None, y0PenaltyList= None, r0PenaltyList= None):
        
        self.seed = seed
        np.random.seed(seed)

        # - - - - - - - - - - amebsa - - - - - - - - -
# public void amebsa(!ref! double[,] p, double[] y, !ref! double[] pb, !ref! double yb
#            , double ftol, DelFun2D funk, !ref! int iter, double temptr)     
# 
#  !ref! double[,] p
#  !ref! double[] pb
#  !ref! double yb
#  !ref! int iter

# - - - - - - - - get_psum - - - - - - - - - -
    def get_psum(self, p):  # sourcery skip: avoid-builtin-shadow
            
        mpts = len(p)
        ndim = 0 if len(p) == 0 else len(p[0])
        psum = [0 for _ in range(ndim)]
        for n in range(ndim):
            sum = 0.0
            for m in range(mpts):
                sum += p[m][n]
            psum[n] = sum
        return psum #get_psum
# - - - - - - - - - - - - - - - - - - - - - - - -
    def amebsa(self, p0, y0, pb0, yb0, ftol, funk, iter0, temptr):        
        # sourcery skip: avoid-builtin-shadow, low-code-quality
        iter = iter0.arg_value
        #region  comments
        #        
        #         * Multidimensional minimization of the function funk(x) where x[1-1..ndim-1] is a vector in
        #         * ndim dimensions, by simulated annealing combined with the downhill simplex method of Nelder
        #         * and Mead. The input matrix p[1-1..ndim+1-1][1..ndim] has ndim+1 rows, each an ndim dimensional
        #         * vector which is a vertex of the starting simplex. Also input are the following: the vector
        #         * y[1-1..ndim+1-1], whose components must be pre-initialized to the values of funk evaluated
        #         * at the ndim+1 vertices (rows) of p
        #         * ftol, the fractional convergence tolerance to be
        #         * achieved in the function value for an early return
        #         * iter, and temptr. The routine makes iter
        #         * function evaluations at an annealing temperature temptr, then returns. You should then decrease
        #         * temptr according to your annealing schedule, reset iter, and call the routine again
        #         * (leaving other arguments unaltered between calls). If iter is returned with a positive value,
        #         * then early convergence and return occurred. If you initialize
        #         * yb to a very large value on the 1-st
        #         * call, then yb and pb[1-1..ndim-1] will subsequently return the best function value and point ever
        #         * encountered (even if it is no longer a point in the simplex).
        #endregion        

        p = p0.arg_value
        mpts = len(p)
        ndim = 0 if len(p) == 0 else len(p[0])
        self._tt = -temptr
        psum = self.get_psum(p)
        y = y0 #.arg_value
        while True:
            ilo = 0
            ihi = 1
            ynhi = ylo = y[0] + self._tt * np.log(np.random.rand())
            yhi = y[1] + self._tt * np.log(np.random.rand()) 

            if ylo > yhi:
                ihi = 0
                ilo = 1
                ynhi = yhi
                yhi = ylo
                ylo = ynhi

            for i in range(3,mpts+1):

                yt = y[i - 1] + self._tt * np.log(np.random.rand())

                if yt <= ylo:
                    ilo = i - 1
                    ylo = yt
                if yt > yhi:
                    ynhi = yhi
                    ihi = i - 1
                    yhi = yt
                elif yt > ynhi:
                    ynhi = yt
            rtol = 2 * abs(yhi - ylo) / (abs(yhi) + abs(ylo))
            #                
            #                 * Compute the fractional range from highest to lowest and return if satisfactory.
            #                 * If returning, put best point and value in
            #                
            if (rtol < ftol or iter < 0):                
                y[0], y[ilo] = y[ilo], y[0] 

                for n in range(ndim):                    
                    p[0][n], p[ilo][n] = p[ilo][ n], p[0][ n] 
                break

            iter -= 2 #!ref! int iter
            #                
            #                 * Begin a new iteration. First extrapolate by a factor -1 through the face of the simplex
            #                 * across from the high point, i.e., reflect the simplex from the high point. 
            temp_ref_y = RefObject(y)
            temp_ref_psum = RefObject(psum)
            temp_ref_yhi = RefObject(yhi)

            #ytry = amotsa(ref p, ref y, ref psum, ref pb, ref yb, funk, ihi, ref yhi, -1);
            ytry = self.amotsa(p, temp_ref_y, temp_ref_psum, pb0, yb0, funk, ihi, temp_ref_yhi, -1)

            yhi = temp_ref_yhi.arg_value
            psum = temp_ref_psum.arg_value
            y = temp_ref_y.arg_value
            if ytry <= ylo:
                temp_ref_y2 = RefObject(y)
                temp_ref_psum2 = RefObject(psum)
                temp_ref_yhi2 = RefObject(yhi)

                #ytry = amotsa(ref p, ref y, ref psum, ref pb, ref yb, funk, ihi, ref yhi, 2);
                ytry = self.amotsa(p, temp_ref_y2, temp_ref_psum2, pb0, yb0, funk, ihi, temp_ref_yhi2, 2)
                yhi = temp_ref_yhi2.arg_value
                psum = temp_ref_psum2.arg_value
                y = temp_ref_y2.arg_value
            elif ytry >= ynhi:
                temp_ref_y3 = RefObject(y)
                temp_ref_psum3 = RefObject(psum)
                ysave = yhi
                temp_ref_yhi3 = RefObject(yhi)

                #ytry = amotsa(ref p, ref y, ref psum, ref pb, ref yb, funk, ihi, ref yhi, 0.5);
                ytry = self.amotsa(p, temp_ref_y3, temp_ref_psum3, pb0, yb0, funk, ihi, temp_ref_yhi3, 0.5)

                yhi = temp_ref_yhi3.arg_value
                psum = temp_ref_psum3.arg_value
                y = temp_ref_y3.arg_value

                if ytry >= ysave:
                    for i in range(mpts):
                        if i != ilo:
                            for j in range(0,ndim):
                                psum[j] = 0.5 * (p[i][j] + p[ilo][j])
                                p[i][j] = psum[j]
                            y[i] = funk(psum)

                    iter -= ndim
                    psum = self.get_psum(p)
            else:
                iter += 1 

        iter0.arg_value=iter                                    
        # - - - - - - - amotsa- - - - - - - -
        #        
        #         * Extrapolates by a factor fac through the face of the simplex across
        #         * from the high point, tries
        #         * it, and replaces the high point if the new point is better.
        #         
    # private double amotsa(ref double[,] p, ref double[] y, ref double[] psum
    #         , ref double[] pb, ref double yb, DelFun2D funk, int ihi, ref double yhi
    #         , double fac)

# ref double[,] p, 
# ref double[] y, 
# ref double[] psum
# ref double[] pb, 
# ref double yb, 
# DelFun2D funk, int ihi, 
# ref double yhi

    def amotsa(self, #ref
               p0, #ref 
               y0, #ref 
               psum0, #ref 
               pb0, #ref 
               yb0, funk, ihi, #ref 
               yhi0, fac):
        # j = None
        # fac1 = None
        # fac2 = None
        # yflu = None
        # ytry = None
        p=p0 #.arg_value
        ndim = 0 if len(p) == 0 else len(p[0])
        ptry = [0 for _ in range(ndim)]
        fac1 = (1.0 - fac) / ndim
        fac2 = fac1 - fac

#C# TO PYTHON CONVERTER TODO TASK: The following assignments within expression was not converted by C# to Python Converter:
#ORIGINAL LINE: for (j = 0; j < ndim; j++)
            #for (j = 0; j < ndim; j += 1)
        psum = psum0.arg_value
        for j in range(ndim):
            ptry[j] = psum[j] * fac1 - p[ihi][j] * fac2

        ytry = funk(ptry)
        yb = yb0.arg_value
        if ytry <= yb:

#C# TO PYTHON CONVERTER TODO TASK: The following assignments within expression was not converted by C# to Python Converter:
#ORIGINAL LINE: for (j = 0; j < ndim; j++)
                #for (j = 0; j < ndim; j += 1)
            pb = pb0.arg_value
            for j in range(ndim):
                pb[j] = ptry[j]
            yb = ytry
            yb0.arg_value = yb

        #temp_ref__idum = RefObject(self._idum)
        yflu = ytry - self._tt * np.log(np.random.rand()) #self._ran1(temp_ref__idum))
        #self._idum = temp_ref__idum.arg_value
            #             
            #             * We added a thermal fluctuation to all the current
            #             * vertices, but we subtract it here, so as to give the simplex
            #             * a thermal Brownian motion: It likes to accept any suggested change. 
            #     

        yhi= yhi0.arg_value  
        y = y0.arg_value      
        if yflu < yhi:
            y[ihi] = ytry
            yhi = yflu
#C# TO PYTHON CONVERTER TODO TASK: The following assignments within expression was not converted by C# to Python Converter:
#ORIGINAL LINE: for (j = 0; j < ndim; j++)
                #for (j = 0; j < ndim; j += 1)

            for j in range(ndim):
                # psum.arg_value[j] += ptry[j] - p.arg_value[ihi][j]
                # p.arg_value[ihi][j] = ptry[j]
                psum[j] += ptry[j] - p[ihi][j]
                p[ihi][j] = ptry[j]

        return yflu 
    #amotsa

'''
Ch.17. 17.4
Driver routine for solution of two point boundary value problems by relaxation. itmax is the
maximum number of iterations. conv is the convergence criterion (see text). slowc controls
the fraction of corrections actually used after each iteration. scalv[1..ne] contains typical
sizes for each dependent variable, used to weight errors. indexv[1..ne] lists the column
ordering of variables used to construct the matrix s[1..ne][1..2*ne+1] of derivatives. (The
nb boundary conditions at the fist mesh point must contain some dependence on the fist nb
variables listed in indexv.) The problem involves ne equations for ne adjustable dependent
variables at each point. At the fist mesh point there are nb boundary conditions. There are a
total of m mesh points. y[1..ne][1..m] is the two-dimensional array that contains the initial
guess for all the dependent variables at each mesh point. On each iteration, it is updated by the
calculated correction. The arrays c[1..ne][1..ne-nb+1][1..m+1] and s supply dummy
storage used by the relaxation code.

int main(void) /* Program sfroid */
Sample program using solvde. Computes eigenvalues of spheroidal harmonics Smn(x; c) for
m >= 0 and n >= m. In the program, m is mm, c^2 is c2, and gamma of equation (17.4.20) is anorm.
'''

class BvpClass:
        def __init__(self) -> None:                
            self._M = 40
            #self._M = 10
            self._NE = 3
            self._NB = 1
            self._NYJ = self._NE
            self._NYK = self._M + 1
# - - - - - MainBvpClass- - - -
        def MainBvpClass(self):
                print("Entering MainBvpClass:")
                
                conv = 0
                deriv = 0
                fac1 = 0
                fac2 = 0
                q1 = 0
                slowc = 0
                indexv = [0 for _ in range(self._NE)]
                scalv = [0 for _ in range(self._NE)]
                
                y = np.zeros((self._NYJ, self._NYK))

                NR = NrClass()
                NR._mpt = self._M + 1
                NR._x_p = [0 for _ in range(self._M + 1)]
                x = NR._x_p
                itmax = 100
                conv = 1.0e-14
                slowc = 1.0
                NR._h = 1.0 / self._M
               
                NR._mm = 3
                NR._n = 5

                NR._mm = 4
                NR._n = 11
               
                if (NR._n + NR._mm & 1) != 0:
                        indexv[0] = 0
                        indexv[1] = 1
                else:
                        indexv[0] = 1
                        indexv[1] = 0
                indexv[2] = 2
                NR._anorm = 1.0
                if NR._mm != 0:
                    q1 = NR._n

                    for i in range(1, NR._mm+1):
                        NR._anorm = -0.5 * NR._anorm * (NR._n + i) * (q1 / i)
                        q1 -= 1

                for k in range(self._M):
                    x[k] = k * NR._h
                    
                    fac1 = 1.0 - x[k] * x[k]
                    fac2 = np.exp((-NR._mm / 2.0) * np.log(fac1))
                    
                    y[0,k] = NR.plgndr(NR._n, NR._mm, x[k]) * fac2

                    deriv = -((NR._n - NR._mm + 1) * NR.plgndr(NR._n + 1, NR._mm, x[k]) 
                              - (NR._n + 1) * x[k] * NR.plgndr(NR._n, NR._mm, x[k])) / fac1
                    
                    y[1,k] = NR._mm * x[k] * y[0,k] / fac1 + deriv * fac2
                    y[2,k] = NR._n * (NR._n + 1) - NR._mm * (NR._mm + 1)

                x[self._M] = 1.0

                y[0,self._M] = NR._anorm
                y[2,self._M] = NR._n * (NR._n + 1) - NR._mm * (NR._mm + 1)
                y[1,self._M] = (y[2,self._M] - NR._c2) * y[0,self._M] / (2.0 * (NR._mm + 1.0))

                scalv[0] = abs(NR._anorm)
                scalv[1] = max(y[1,self._M], scalv[0])
                scalv[2] = max(y[2,self._M], 1.0)

                ardat = [16, 20, -16, -20, 0.1, -1]
                for item in ardat:

                        print(f"Iter\tError\t   FAS")

                        NR._c2 = item
                        NR.solvde(itmax, conv, slowc, scalv, indexv, self._NB, y)

                        #print("\n", end = '')
                        print(f"\nm = {NR._mm}   n = {NR._n}   c^2 = {NR._c2}   lamda = {y[2,0] + NR._mm * (NR._mm + 1):.7}")

                        print("\n- - - - - - - - - - - - -\n")

                print("Leaving MainBvpClass.")

class NrClass:

        def __init__(self):
            #instance fields found by C# to Python Converter:
            self._mm = 0
            self._n = 0
            self._mpt = 0
            self._x_p = None
            self._h = 0
            self._c2 = 0.0
            self._anorm = 0
        # - - - - - - - plgndr- - - - - - - - - - - -
        def plgndr(self, l, m, x):           
                fact = 0
                pll = 0
                pmm = 0
                pmmp1 = 0
                somx2 = 0

                if m < 0 or m > l or abs(x) > 1.0:
                    self._nrerror("Bad arguments in routine plgndr")
                pmm = 1.0
                if m > 0:
                        somx2 = math.sqrt((1.0 - x) * (1.0 + x))
                        fact = 1.0

                        for _ in range(1,m+1):
                                pmm *= -fact * somx2
                                fact += 2.0
                if l == m:
                        return pmm
                pmmp1 = x * (2 * m + 1) * pmm
                if l == (m + 1):
                        return pmmp1

                for ll in range(m + 2, l+1):
                    pll = (x * (2 * ll - 1) * pmmp1 - (ll + m - 1) * pmm) / (ll - m)
                    pmm = pmmp1
                    pmmp1 = pll
                return pll
        # - - - - - - - solvde- - - - - - - - - - - -
        def solvde(self, itmax, conv, slowc, scalv, indexv, nb, y):            
                err = 0
                errj = 0
                fac = 0
                vmax = 0
                vz = 0
                
                ne = y.shape[0]
                m = y.shape[1]

                kmax = [0 for _ in range(ne)]
                ermax = [0 for _ in range(ne)]
                
                c = np.zeros((ne, ne - nb + 1, m + 1))                 
                s = np.zeros((ne, 2 * ne + 1)) 
                k1 = 0
                k2 = m
                nvars = ne * m
                j1 = 0
                j2 = nb
                j3 = nb
                j4 = ne
                j5 = j4 + j1
                j6 = j4 + j2
                j7 = j4 + j3
                j8 = j4 + j4
                j9 = j8 + j1
                ic1 = 0
                ic2 = ne - nb
                ic3 = ic2
                ic4 = ne
                jc1 = 0
                jcf = ic3

                for it in range(itmax):
                        k = k1
                        self.difeq(k, k1, k2, j9, ic3, ic4, indexv, s, y)
                        self.pinvs(ic3, ic4, j5, j9, jc1, k1, c, s)

                        for k in range(k1 + 1, k2):
                            kp = k
                            
                            self.difeq(k, k1, k2, j9, ic1, ic4, indexv, s, y)
                            
                            self.red(ic1, ic4, j1, j2, j3, j4, j9, ic3, jc1, jcf, kp, c, s)
                            
                            self.pinvs(ic1, ic4, j3, j9, jc1, k, c, s)
                            
                        k = k2
                        
                        self.difeq(k, k1, k2, j9, ic1, ic2, indexv, s, y)
                        
                        self.red(ic1, ic2, j5, j6, j7, j8, j9, ic3, jc1, jcf, k2, c, s)
                        
                        self.pinvs(ic1, ic2, j7, j9, jcf, k2, c, s)
                        self.bksub(ic4, nb, jcf, k1, k2, c)
                        
                        err = 0.0
                        for j in range(ic4):
                                jv = indexv[j]
                                errj = vmax = 0.0
                                km = 0

                                for k in range(k1,k2):
                                    vz = abs(c[jv][0][k])
                                    if vz > vmax:
                                        vmax = vz
                                        km = k + 1
                                    errj += vz
                                err += errj / scalv[j]
                                ermax[j] = c[jv][0][km - 1] / scalv[j]
                                kmax[j] = km
                        
                        err /= nvars                        
                        fac = (slowc / err if err > slowc else 1.0)
                        for j in range(ic4):
                                jv = indexv[j]

                                for k in range(k1,k2):
                                    y[j][k] -= fac * c[jv][0][k]
                        
                        print(f"{it}", end = '')
                        print("{0:>13.6F}".format(err), end = '')
                        print("{0:>12.6F}".format(fac))
                        
                        if err < conv:
                            return
                self._nrerror("Too many iterations in solvde") #solvde
        # - - - - - - - - - - difeq- - - - - - - - -
        #void difeq(int k, int k1, int k2, int jsf, int is1, int isf, int[] indexv, ref double[,] s, double[,] y)
        def difeq(self, k, k1, k2, jsf, is1, isf, indexv, s, y):
                temp = 0
                temp1 = 0
                temp2 = 0

                if k == k1:
                        if (self._n + self._mm & 1) != 0:
                            s[2][3 + indexv[0]] = 1.0
                            s[2][3 + indexv[1]] = 0.0
                            s[2][3 + indexv[2]] = 0.0
                            s[2][jsf] = y[0][0]
                        else:
                            s[2][3 + indexv[0]] = 0.0
                            s[2][3 + indexv[1]] = 1.0
                            s[2][3 + indexv[2]] = 0.0
                            s[2][jsf] = y[1][0]
                elif k > k2 - 1:
                    s[0][3 + indexv[0]] = -(y[2][self._mpt - 1] - self._c2) / (2.0 * (self._mm + 1.0))
                    s[0][3 + indexv[1]] = 1.0
                    s[0][3 + indexv[2]] = -y[0][self._mpt - 1] / (2.0 * (self._mm + 1.0))
                    s[0][jsf] = y[1][self._mpt - 1] - (y[2][self._mpt - 1] 
                                                       - self._c2) * y[0][self._mpt - 1] / (2.0 * (self._mm + 1.0))
                    s[1][3 + indexv[0]] = 1.0
                    s[1][3 + indexv[1]] = 0.0
                    s[1][3 + indexv[2]] = 0.0
                    s[1][jsf] = y[0][self._mpt - 1] - self._anorm
                else:
                        s[0][indexv[0]] = -1.0
                        s[0][indexv[1]] = -0.5 * self._h
                        s[0][indexv[2]] = 0.0
                        s[0][3 + indexv[0]] = 1.0
                        s[0][3 + indexv[1]] = -0.5 * self._h
                        s[0][3 + indexv[2]] = 0.0
                        x = self._x_p
                        temp1 = x[k] + x[k - 1]
                        temp = self._h / (1.0 - temp1**2 * 0.25)
                        temp2 = 0.5 * (y[2][k] + y[2][k - 1]) - self._c2 * 0.25 * temp1 * temp1
                        s[1][indexv[0]] = temp * temp2 * 0.5
                        s[1][indexv[1]] = -1.0 - 0.5 * temp * (self._mm + 1.0) * temp1
                        s[1][indexv[2]] = 0.25 * temp * (y[0][k] + y[0][k - 1])
                        s[1][3 + indexv[0]] = s[1][indexv[0]]
                        s[1][3 + indexv[1]] = 2.0 + s[1][indexv[1]]
                        s[1][3 + indexv[2]] = s[1][indexv[2]]
                        s[2][indexv[0]] = 0.0
                        s[2][indexv[1]] = 0.0
                        s[2][indexv[2]] = -1.0
                        s[2][3 + indexv[0]] = 0.0
                        s[2][3 + indexv[1]] = 0.0
                        s[2][3 + indexv[2]] = 1.0
                        s[0][jsf] = y[0][k] - y[0][k - 1] - 0.5 * self._h * (y[1][k] + y[1][k - 1])
                        s[1][jsf] = y[1][k] - y[1][k - 1] - temp * ((x[k] + x[k - 1]) * 0.5 * (self._mm + 1.0) 
                                                                    * (y[1][k] + y[1][k - 1]) - temp2 * 0.5 * (y[0][k] + y[0][k - 1]))
                        s[2][jsf] = y[2][k] - y[2][k - 1] 
                        tmp11 = 1
                        #difeq
        # - - - - - - - pinvs - - - - - - - - - -
        #void pinvs(int ie1, int ie2, int je1, int jsf, int jc1, int k, ref double[, ,] c, ref double[,] s)
        def pinvs(self, ie1, ie2, je1, jsf, jc1, k, c, s):
                # sourcery skip: low-code-quality
                                
                jpiv = 0
                jp = 0
                
                ipiv = 0
                
                pivinv = 0
                piv = 0
                dum = 0
                big = 0

                iesize = ie2 - ie1
                indxr = [0 for _ in range(iesize)]
                pscl = [0 for _ in range(iesize)]
                je2 = je1 + iesize

                for i in range(ie1,ie2):
                    big = 0.0

                    for j in range(je1,je2):
                        if abs(s[i][j]) > big:
                            big = abs(s[i][j])
                    if big == 0.0:
                        self._nrerror("Singular matrix - row all 0, in pinvs")

                    pscl[i - ie1] = 1.0 / big
                    indxr[i - ie1] = 0

                for _ in range(iesize):
                        piv = 0.0

                        for i in range(ie1,ie2):
                            if indxr[i - ie1] == 0:
                                big = 0.0

                                for j in range(je1,je2):
                                    if abs(s[i][j]) > big:
                                        jp = j
                                        big = abs(s[i][j])
                                if big * pscl[i - ie1] > piv:
                                    ipiv = i
                                    jpiv = jp
                                    piv = big * pscl[i - ie1]
                        if s[ipiv][jpiv] == 0.0:
                            self._nrerror("Singular matrix in routine pinvs")
                        indxr[ipiv - ie1] = jpiv + 1
                        pivinv = 1.0 / s[ipiv][jpiv]

                        for j in range(je1,jsf+1):
                            s[ipiv][j] *= pivinv
                        s[ipiv][jpiv] = 1.0

                        for i in range(ie1,ie2):
                                if indxr[i - ie1] != jpiv + 1 and s[i][jpiv] != 0.0:
                                        dum = s[i][jpiv]

                                        for j in range(je1,jsf+1):
                                            s[i][j] -= dum * s[ipiv][j]
                                        s[i][jpiv] = 0.0
                jcoff = jc1 - je2
                icoff = ie1 - je1

                for i in range(ie1,ie2):
                    irow = indxr[i - ie1] + icoff

                    for j in range(je2,jsf+1):
                        c[irow - 1][j + jcoff][k] = s[i][j]
        # - - - - - - - - - red- - - - - - - - - -
        # void red(int iz1, int iz2, int jz1, int jz2, int jm1, int jm2, int jmf
        #     , int ic1, int jc1, int jcf, int kc, double[, ,] c, ref double[,] s)
        def red(self, iz1, iz2, jz1, jz2, jm1, jm2, jmf, ic1, jc1, jcf, kc, c, s):
            vx = 0

            loff = jc1 - jm1
            ic = ic1
            for j in range(jz1, jz2):
                for l in range(jm1, jm2):
                    vx = c[ic][l + loff][kc - 1]
                    for i in range(iz1, iz2):
                        s[i][l] -= s[i][j] * vx
                vx = c[ic][jcf][kc - 1]
                for i in range(iz1, iz2):
                    s[i][jmf] -= s[i][j] * vx
                ic += 1 #red
        # - - - - - - - - - - - - bksub- - - - - - -
        #void bksub(int ne, int nb, int jf, int k1, int k2, ref double[, ,] c)
        def bksub(self, ne, nb, jf, k1, k2, c):
            
            xx = 0
            nbf = ne - nb
            im = 1

#ORIGINAL LINE: for (k = k2 - 1; k >= k1; k--)
            for k in range(k2-1, k1+1, -1):
                if k == k1:
                    im = nbf + 1
                kp = k + 1

#ORIGINAL LINE: for (j = 0; j < nbf; j++)
                for j in range(nbf):
                    xx = c[j][jf][kp]

#ORIGINAL LINE: for (i = im - 1; i < ne; i++)
                    for i in range(im-1,ne):
                        c[i][jf][k] -= c[i][j][k] * xx

#ORIGINAL LINE: for (k = k1; k < k2; k++)
            for k in range(k1,k2):
                kp = k + 1

#ORIGINAL LINE: for (i = 0; i < nb; i++)
                for i in range(nb):
                    c[i][0][k] = c[i + nbf][jf][k]

#ORIGINAL LINE: for (i = 0; i < nbf; i++)
                for i in range(nbf):
                    c[i + nb][0][k] = c[i][jf][kp] #bksub
        # - - - - - nrerror- - - -
        def _nrerror(self, s):
            raise Exception(s)
