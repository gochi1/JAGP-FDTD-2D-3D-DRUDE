import PySimpleGUI as sg    
#import PySimpleGUI as sg
sg.set_options(font=('Arial', 16-6),element_padding=(1,1))
sg.theme('LightGreen')

# region import
from posixpath import split
import tkinter.filedialog
import time
import os
import sys
from ArchFDTD_17c import ColorPrintG,ColorPrintY,ColorPrintR,ColorPrintC,ColorPrintM
from ArchFDTD_17c import saveDict,readDict,ChangeFileName,timerBgn

from datetime import datetime
from MainClassFdtdDrude3D_17c import MainClass_3D
from MainClassFdtdDrude2D_17c import MainClass_2D

# endregion

#- - - - - - - class MyGui3sg- - - - - - - - - -
class MyGui3sg():
    os.system('cls')
    listEntries = []  
    _fileNameLast = "!LastLaserSgStrPy.txt"
    _fileNameNew = _fileNameLast
    print('\nStart:\n')

    titlesDictNames = {
         
        "LengthScale": '1e-6 #m',
        "indRefr": '1.35 #ind.refr of ?',
        "sizeXYBgn": '100 #size in XY',
        "shiftCNT": ' 2 #shift of CNT lattice',
        "hCyl": '88 # h of 3D CNT',
        
        "drudeSiGmE": '1e-3,1e-3 #sigma, gamma',        
        "drudeOmegaP": '2.0e12 #wP [Hz] of CNT',
        "ijStepC": '12,12 #step CNT in lattice',        
        "drudeOmegaPh": '1e-3 #wP magn Hz',
        "seed": '17 #seed for np',
        "tFin": '20 #t fin of FDTD',
        "randRegim": '1 #0,1 ??',
        "zBgn": '30 #z-plane 3D visual.',
        "cylsXY": '6,6 #nmb of CNT in XY',
        
        "dim": '3 #2,3 dim of sys', 
        "NSoc": '30 #init nmb of socs', 
        "Nz": '100 # size in 3D z direct',
        "width": '0.35 # width/wall of CNT', # ??
        "tOff": '1000,50 #t socs off, widthPump',
        "animFld": 'False #animate fld detector',
        "diExt": '12 #diam. of CNT', # ??
        "wlengthSoc": '0.55 # wavelength of soc, mkm',
        "regPlaneSoc": '0,0.01 #reg,amp of plane wave',
        
        "omegaA": '1e0 #??', #??
        "GeomSocs":"RandSocs,20 #reg,param. of socs" # string
    }
    # - - - - - __init__- - - - - - - - - - - - - - - - - - - - -
    def __init__(self, g=0):          
        sg.theme('LightGreen')
        os.system('cls')
        
        now = datetime.now(); print(now)        
        print("Read file: " + self._fileNameNew)
        print("\n\tCalculation:\n")               
#
        #if 1:
        self.layout = []  
        wdth = 15-8+0
        valuesRegime = ["Save nothing","Save plots png","Save multi plots 2D png"]
        comboInfo=[('1e-6', '1e-7') #"LengthScale"
                       ,('1.2', '1.35')#"indRefr"
                       ,('100', '160') #sizeXYBgn in plane XY
                       ,('11', '12') #shiftCNT
                       ,(' 50', '60') #hCyl
                    #    ,('1e-4', '1e-3') #drudeSigmaE
                    #    ,('1e-5', '1e-6') #drudeGammaE
                       ,('1e-4, 1e-3') #drudeSigmaE
                       ,('1e12', '1e13') #drudeOmegaP
                       ,('15,15', '16,16') #iStepC
                       #,('15', '16') #jStepC
                       ,('1e-3', ' 1e-4') #drudeOmegaPh
                       ,('1', '2') #seed
                       ,('11', '50', '100', '150', '200') #tFin
                       ,('1', '2') #randRegim
                       ,('48', '50') #zBgn
                       ,('10,10', '12,12') #cylsX
                       #,(' 10', '12') #cylsY
                       ,(' 2', ' 3') #dim
                       ,('9', '25', '40') #NSoc
                       ,('80', '100') #Nz
                       ,('0.4', '0.5') #width
                       ,('1120', '1220,10', '1000,20') #tOff
                       ,('False', 'True') #anim fld detector
                       ,('12', '15') #diExt
                       ,('0.55', '0.45') #wlengthSoc, mkm
                       ,('0,0', '1,1e-1', '2,1e-1') #regPlaneSoc
                       #,('0','1e-1','1e-2','1e-3') #ampPlaneSoc
                       ,('1', '0.5') #omegaA
                       ,('RandSocs,12,16', 'RandSocs,20', 'CassiniSocs,1.01,15', "CassiniSocs,1.001,21,9", 'CassiniSocs,0.95,10', 'RandCylSocs,20', 'PeriodicSocs,20') 
            ]

        N=len(self.titlesDictNames)
        #for ii in range(N):            
        for ii in range(28-3):            
            val=list(self.titlesDictNames.values())[ii]
            nameI = list(self.titlesDictNames)[ii] 
            if 0: #(abs(tmp)>1e3):
                tmp1=f'{tmp:.3E}'
                tmp=float(tmp1)                
            else:
                self.layout.append(
                 [sg.Text(text =f"{nameI}: "
                  , size=(wdth+6-2, 1)), sg.Combo(values=comboInfo[ii]
                    , default_value=val, key=nameI, size=(29+20,1))], 
            )  
        # - - - - end for ii                 
        
        valuesRegime = ("Save nothing","Save plots png","Save multi plots 2D png","Save multi plots 3D png","Save plots 2D y 3D png")        

        valWhatCalc = self.titlesDictNames.get("key_whatCalc")
        valWhatCalc = "I vs Wp" if valWhatCalc==None else valWhatCalc

        valCalcNF = self.titlesDictNames.get("key_calcNF")
        valCalcNF = False if valCalcNF==None else valCalcNF

        valDebug = self.titlesDictNames.get("key_debug")
        valDebug = False if valDebug==None else valDebug

        valSaveMatlab = self.titlesDictNames.get("key_saveMlab")
        valSaveMatlab = False if valSaveMatlab==None else valSaveMatlab

        valSaveFigs = self.titlesDictNames.get("key_saveFigs")
        valSaveFigs = "Save nothing" if valSaveFigs==None else valSaveFigs

        self.layout.append( [ 
               [sg.Checkbox("debug", size=(12-4, 1), default=valDebug, key="key_debug"), 
                sg.Checkbox("Save Matlab", size=(20, 1), default=valSaveMatlab, key="key_saveMlab"),]

               ,[sg.Text("Regime", size=(15 - 8, 1)),                
                 sg.Combo( default_value=valSaveFigs, key="key_saveFigs", size=(49, 1),values = valuesRegime),]                 
               
               ,[sg.Input(visible=False, enable_events=True, key='-IN-')
               , sg.Button("Run",size=(5+3,1), key="key_run")
               , sg.Button("Read last",size=(5+3,1)), sg.Exit(size=(5+3,1))]
               
               ,[sg.Checkbox("Calc NF",  default=valCalcNF, key="key_calcNF")
               , sg.Button("Save file",size=(5+3,1))
               , sg.Button("Open file",size=(5+3,1))]
               
               ,[sg.Text("WhatCalc", size=(15 - 6, 1)),
                sg.Combo( default_value=valWhatCalc, key="key_whatCalc", size=(49, 1), values = ["I vs Wp","Main FDTD","Corr vs Wp","Corr vs Wp plot"],readonly=True)]                   
               ]) 

#         valDebug = self.titlesDictNames.get("key_debug")
#         valDebug = False if valCalcNF==None else valDebug

#         valSaveMatlab = self.titlesDictNames.get("key_saveMlab")
#         valSaveMatlab = False if valCalcNF==None else valSaveMatlab
 
               
    #end  __init__  
#end class MyGui:        
        window = sg.Window('Window Title', self.layout, size=(300-40+20, 800-20*5))  
        #window.close()
        while True:             # Event Loop
            event, values = window.read()              
            #window.close()          

            #if event == 'Save file':
            #    self.SaveFileTitlesDictNames()

            if event == 'Save file':
                self.SaveFileTitlesDictNames(values)

            if event == "Read last":
                window.close()
                self.ReadLast()       

            if event == "Open file":
                window.close()
                self.ReadTitlesDictNames()
            
            if event in (sg.WIN_CLOSED, 'Exit'):
                break
            # When choice has been made, then fill in the listbox with the choices

            if event == 'key_run':
                #window.close()
                self.Calculate(values=values)
                window.close() # close and exit
                # break

        window.close()                  
#region Auxs
    # - - - - - ReadRunLast - - - - - - 
    def ReadRunLast(self):                
        self.ReadLast() 
        self.getInput()
    # - - - - ReadLast- - - - - - - 
    def ReadLast(self):        
        fName= self._fileNameLast
        #https://pythonbasics.org/tkinter-filedialog/        
        #fName = tkinter.filedialog.askopenfilename(title = "Select file",filetypes = (("txt","*.txt"),("all files","*.*")))
        self.listEntries.clear() 
        self.titlesDictNames = readDict(fName)
        self.__init__()
        # self.getInput()
        # sys.exit()
# - - - - - - DoExit- - - - - 
    def DoExit(self):                
        # https://stackoverflow.com/questions/19782075/how-to-stop-terminate-a-python-script-from-running/34029481        
        sys.exit()        
 #- - - - - - - - - - - 
    def ReadTitlesDictNames(self):        
        #fName= self._fileNameLast
        # https://pythonbasics.org/tkinter-filedialog/        
        #fName = tkinter.filedialog.askopenfilename(title = "Select file",filetypes = (("txt","*.txt"),("all files","*.*")))
        fName = sg.popup_get_file('file to open', no_window=True
                                  , file_types=(("txt files","*.txt"),("ALL Files", "*.* *")))

        self._fileNameNew = fName
        self.listEntries.clear() 
        self.titlesDictNames = readDict(fName)
        print("Read: "+fName)
        self.__init__()      
# - - - - - - - - - - -
    
    def SaveFileTitlesDictNames(self, values):
        # Actualizar el diccionario con los valores actuales de la GUI
        for key in self.titlesDictNames:
            if key in values:
                self.titlesDictNames[key] = values[key]
        
        text_file_extensions = ['*.txt']
        ftypes = [    
            ('Archivos de texto', text_file_extensions), 
            ('Todos los archivos', '*')
        ]
        
        fName = tkinter.filedialog.asksaveasfilename(
            filetypes=ftypes,
            defaultextension=".txt"  # Fuerza la extensión .txt
        )
        
        if not fName:
            print("Guardado cancelado.")
            return
        
        try:
            # Guardar el diccionario actualizado
            saveDict(fName, self.titlesDictNames)
            print(f"Archivo guardado exitosamente en {fName}")
        except Exception as e:
            print(f"Error al guardar: {e}")
    
    
    def SaveFileTitlesDictNamesOld(self):
        text_file_extensions = ['*.txt', '*.txT', '*.tXT',  '*.Txt', '*.TXt', '*.TXT', '*.tXt']
        ftypes = [    
            ('test files', text_file_extensions), 
            ('All files', '*'), 
        ]
        #fName = None #self._fileName        
        fName = tkinter.filedialog.asksaveasfilename(filetypes=ftypes)
        # fName = sg.popup_get_file('file to save', no_window=True
        #                           , file_types=(("txt files","*.txt"),("ALL Files", "*.* *")))
        #fName = sg.FileBrowse()
        if fName == "":
            print("fName is empty. Nothing to do. ")
            return
        else:
            saveDict(fName, self.titlesDictNames)       
# - - - - - - - - - - - - - - - - - - - -
    def StrToValueList(self, values, valStr) :#, valOut):
            loc = {}
            str1 = values[valStr] 
            self.titlesDictNames[valStr] = str1
            exec(f'{valStr}=[{str1}]', globals(), loc)
            #exec(f'{valStr}=np.linspace({str1})', globals(), loc)
            valStr = loc[valStr]
            return valStr   
# - - - - - - - - - - - - - - - - - - - -
    def StrToValueArray(self, values, valStr) :#, valOut):
            loc = {}
            str1 = values[valStr] 
            self.titlesDictNames[valStr] = str1
            tr1 = str1.split('#')[0]
            str1 = str1.strip()
            #exec(f'{valStr}=[{str1}]', globals(), loc)
            exec(f'{valStr}=np.linspace({str1})', globals(), loc)
            valStr = loc[valStr]
            return valStr   
 # - - - - - - - - - - - - - - - - - - - -       
    def StrToValueScal(self, values, valStr) :#, valOut):
            loc = {}
            str1 = values[valStr] #self.titlesDictNames['LL']
            self.titlesDictNames[valStr]=str1
            str1 = str1.split('#')[0]
            str1 = str1.strip()
            exec(f'{valStr}={str1}', globals(), loc)
            valStr = loc[valStr]
            return valStr   
 # - - - - - - - - StrToValueScal2- - - - - - - - - - - -       
    def StrToValueScal2(self, values, valStr) :#, valOut):
            loc = {}
            str1 = values[valStr] #self.titlesDictNames['LL']
            self.titlesDictNames[valStr]=str1
            # str1 = str1.split('#')[0]
            # str1 = str1.strip()
            exec(f'{valStr}={str1}', globals(), loc)
            valStr = loc[valStr]
            return valStr   
# - - - - - - - - - StrToValueStrScal- - - - - - - - - - -       
    def StrToValueStrScal(self, values, valStr) :#, valOut):
            loc = {}
            str1 = values[valStr] #self.titlesDictNames['LL']
            str1 = str1.split('#')[0]
            str1 = str1.strip()
            self.titlesDictNames[valStr]=str1
            #self.titlesDictNames[valStr]=str1
            exec(f'{valStr}="{str1}"', globals(), loc)
            valStr = loc[valStr]
            return valStr                  
#endregion

# - - - - - - - Calculate- - - - - - - - - - - - -
    def Calculate(self, values):  
        ColorPrintG("\nStart Calculate:")
        print(self.titlesDictNames)
        
        os.system("cls")
        
        now = datetime.now()
        print(now)
        
        print(f"Read file: {self._fileNameNew}")
        ColorPrintC("\n\tCalculation:\n")
#         for ii in range(len(self.listEntries)):

#             rr = self.listEntries[ii]
#             rrNum = float(rr.get())
#             rrStr = f"{rrNum:.2g}"
#             print(f"{list(self.titlesDictNames)[ii]}--->{rrStr}")
#             name1 = list(self.titlesDictNames)[ii]            
#             self.titlesDictNames[name1] = rrNum #rrStr
        # region get values
            
        #wP  = self.StrToValueStrScal(values, 'wP')
        #LengthScaleDrude  = self.StrToValueStrScal(values,"LengthScale")
        LengthScaleDrude  = self.StrToValueScal(values,"LengthScale")
        indRefr  = self.StrToValueScal(values,"indRefr")
        sizeXYBgn  = self.StrToValueScal(values,"sizeXYBgn")
        shiftCNT  = self.StrToValueScal(values,"shiftCNT")
        hCyl  = self.StrToValueScal(values,"hCyl")
        
        drudeSiGmE = self.StrToValueStrScal(values,"drudeSiGmE")
        #"drudeGammaE": '',
        drudeSiGmE  = self.StrToValueStrScal(values,"drudeSiGmE")
        ijStepC  = self.StrToValueStrScal(values,"ijStepC")
        #"jStepC": 12, #int dimless
        drudeOmegaP  = self.StrToValueScal(values,"drudeOmegaP")
        drudeOmegaPh  = self.StrToValueScal(values,"drudeOmegaPh")
        seed  = self.StrToValueScal(values,"seed")

        tFin  = self.StrToValueScal(values,"tFin")
        randRegim  = self.StrToValueScal(values,"randRegim")
        zBgn  = self.StrToValueScal(values,"zBgn")
        cylsXY  = self.StrToValueStrScal(values,"cylsXY")
        #cylsY  = self.StrToValueStrScal(values,"cylsY")
        dim  = self.StrToValueScal(values,"dim") 
        NSoc  = self.StrToValueScal(values,"NSoc") 
        Nz  = self.StrToValueScal(values,"Nz")
        width  = self.StrToValueScal(values,"width")
        tOff  = self.StrToValueStrScal(values,"tOff")
        animFld  = self.StrToValueScal(values,"animFld")
        diExt  = self.StrToValueScal(values,"diExt")
        wlengthSoc  = self.StrToValueScal(values,"wlengthSoc")
        regPlaneSoc  = self.StrToValueStrScal(values,"regPlaneSoc")
        #ampPlaneSoc  = self.StrToValueStrScal(values,"ampPlaneSoc")       
        omegaA  = self.StrToValueScal(values,"omegaA")
        GeomSocs  = self.StrToValueStrScal(values,"GeomSocs")
        
        # save to file
        dictFilefName = self._fileNameLast
        dictMerge = self.titlesDictNames #| addDict
        saveDict(dictFilefName, dictMerge)

        fnWithoutExt = os.path.splitext(self._fileNameLast)[0]
        newFileNameLast = ChangeFileName(fnWithoutExt, exten=".txt")
        saveDict(newFileNameLast, dictMerge)

        if ',' in regPlaneSoc:
            all = regPlaneSoc.split(',')        
            regPlaneSoc, ampPlaneSoc = all[0], all[1]

        if ',' in cylsXY:
            cylsXYAll = cylsXY.split(',')        
            cylsX, cylsY = cylsXYAll[0], cylsXYAll[1]    

        if ',' in ijStepC:
            ijStepCAll = ijStepC.split(',')        
            iStepC, jStepC = ijStepCAll[0], ijStepCAll[1]

        if ',' in drudeSiGmE:
            drudeSiGmEAll = drudeSiGmE.split(',')        
            drudeSigmaE, drudeGammaE = drudeSiGmEAll[0], drudeSiGmEAll[1]

        if ',' in tOff:
            tOffAll = tOff.split(',')        
            tOff, widthExtPump = tOffAll[0], tOffAll[1]   
            #animFld = showVis == "True"  
        else: 
            widthExtPump = 100   

        choiseOfRegime = values["key_saveFigs"] 
        whatCalc =  values["key_whatCalc"] 
        saveFigs =  values["key_saveFigs"]

        addDict = {"key_whatCalc":whatCalc, "key_saveFigs":saveFigs}    
      
        choiseOfRegime = values["key_saveFigs"] 
        whatCalc =  values["key_whatCalc"] 
        saveFigs =  values["key_saveFigs"]
        
        addDict = {"key_whatCalc":whatCalc, "key_saveFigs":saveFigs}

        start_time = time.time()
        # endregion

        # #https://stackoverflow.com/questions/16373887/how-to-set-the-text-value-content-of-an-entry-widget-using-a-button-in-tkinter

        dictFilefName = self._fileNameLast
        dictMerge = self.titlesDictNames | addDict
        saveDict(dictFilefName, dictMerge)        

        fnWithoutExt = os.path.splitext(self._fileNameLast)[0]
        newFileNameLast = ChangeFileName(fnWithoutExt, exten=".txt")
        saveDict(newFileNameLast, dictMerge)

        isDebug = self.StrToValueScal2(values, "key_debug")
        isSaveMLab = self.StrToValueScal2(values, "key_saveMlab")
        isCalcNF = self.StrToValueScal2(values, "key_calcNF")
        print(f"{isDebug=},{isSaveMLab=},{isCalcNF=}, ")
        
        #ColorPrintM(f"\tchoiseOfRegime ---> {choiseOfRegime}")
        # region dim=3
        
        dictFilefName = self._fileNameLast
        dictMerge = self.titlesDictNames | addDict
        saveDict(dictFilefName, dictMerge)
        isShowCorrelPlot = True
        #isShowCorrelPlot = False
        if dim == 3:
             mainClass = MainClass_3D(
                LengthScale=float(LengthScaleDrude),
                indRefr=float(indRefr),
                sizeXYBgn=int(sizeXYBgn),
                shiftCNT=int(shiftCNT),
                hCyl=int(hCyl),
                ampPlaneSoc=float(ampPlaneSoc),
                drudeSigmaE=float(drudeSigmaE),
                drudeGammaE=float(drudeGammaE),
                drudeOmegaP=float(drudeOmegaP),
                iStepC=int(iStepC),
                jStepC=int(jStepC),
                drudeOmegaPh=float(drudeOmegaPh),
                seed=int(seed),
                tFin=int(tFin),
                randRegime=int(randRegim),
                zBgn=int(zBgn),
                cylsX=int(cylsX),
                cylsY=int(cylsY),
                dim=int(dim),
                NSoc=int(NSoc),
                Nz=int(Nz),
                width=float(width),
                tOff=int(tOff),
                animFld=animFld,
                diExt=float(diExt),
                wlengthSoc=float(wlengthSoc),                
                debug=self.StrToValueScal2(values, "key_debug"),
                #debug=valDebug,
                
                saveMLab=self.StrToValueScal2(values, "key_saveMlab"),
                
                calcNF=self.StrToValueScal2(values, "key_calcNF"),
                #laserFact=laserFact,
                omegaA=float(omegaA),
                choiseOfRegime=choiseOfRegime,                
                regPlaneSoc=int(regPlaneSoc),
                geomSocInfo = GeomSocs,
                isShowCorrelPlot = isShowCorrelPlot,
                widthExtPump = float(widthExtPump),
                #animFld = bool(animFld)
            )
             
             match whatCalc:
                case "I vs Wp":
                    mainClass.MainWpCalc_3D(whatCalc)
                case "Corr vs Wp":
                    mainClass.MainWpCalc_3D(whatCalc)  
                case "Corr vs Wp plot":
                    mainClass.MainWpCalc_3D(whatCalc)     
                case "Main FDTD":
                    mainClass.MainClassCalcFDTD_3D()
            
            
        else:  # dim=2
            #isShowCorrelPlot = True
            #isShowCorrelPlot = False
            mainClass = MainClass_2D(
                LengthScale=float(LengthScaleDrude),
                indRefr=float(indRefr),
                sizeXYBgn=int(sizeXYBgn),
                shiftCNT=int(shiftCNT),
                hCyl=int(hCyl),
                ampPlaneSoc=float(ampPlaneSoc),
                drudeSigmaE=float(drudeSigmaE),
                drudeGammaE=float(drudeGammaE),
                drudeOmegaP=float(drudeOmegaP),
                iStepC=int(iStepC),
                jStepC=int(jStepC),
                drudeOmegaPh=float(drudeOmegaPh),
                seed=int(seed),
                tFin=int(tFin),
                randRegime=int(randRegim),
                zBgn=int(zBgn),
                cylsX=int(cylsX),
                cylsY=int(cylsY),
                dim=int(dim),
                NSoc=int(NSoc),
                Nz=int(Nz),
                width=float(width),
                tOff=int(tOff),
                animFld=animFld,
                diExt=float(diExt),
                wlengthSoc=float(wlengthSoc),                
                debug=self.StrToValueScal2(values, "key_debug"),
                #debug=valDebug,
                
                saveMLab=self.StrToValueScal2(values, "key_saveMlab"),
                
                calcNF=self.StrToValueScal2(values, "key_calcNF"),
                #laserFact=laserFact,
                omegaA=float(omegaA),
                choiseOfRegime=choiseOfRegime,                
                regPlaneSoc=int(regPlaneSoc),
                geomSocInfo = GeomSocs,
                isShowCorrelPlot = isShowCorrelPlot,
                widthExtPump = float(widthExtPump)
                #animFld = animFld
            )

            match whatCalc:
                case "I vs Wp":
                    mainClass.MainWpCalc_2D(whatCalc)
                case "Corr vs Wp":
                    mainClass.MainWpCalc_2D(whatCalc)   
                case "Corr vs Wp plot":
                    mainClass.MainWpCalc_2D(whatCalc)         
                case "Main FDTD":
                    mainClass.MainClassCalcFDTD_2D()
            
        # endregion
        print("\n- Done Gui getInput. Time %.3s sec. ---" % (time.time() - start_time))
        
        sg.popup(
            "Information:",
            f"MainCalculation_PDE in Gui.getInput complete: {timerBgn(start_time, time.time())}",
        )
        print("\t GUI waits input...\n")

#=============================================================================================#         
# - - - - -  continue Gui
myGui2 = MyGui3sg()     
print('\nFinish.\n')
