import numpy as np
from scipy.integrate import odeint, solve_ivp
from mpl_toolkits.mplot3d import Axes3D
import math


class Equation4lvl:
    def __init__(self, yParams, widthPump0=100):
        self.yParams = yParams

        self._gammaA = yParams[0]
        self._omegaA = yParams[1]
        self._zetaA = yParams[2]
        self._gammaB = yParams[3]
        self._omegaB = yParams[4]
        self._zetaB = yParams[5]
        self._gammaE = yParams[6]
        self._omegaE = yParams[7]
        self._zetaE = yParams[8]
        self._gammaH = yParams[9]
        self._omegaH = yParams[10]
        self._zetaH = yParams[11]

        self._tau32 = yParams[12]
        self._tau30 = yParams[13]
        self._tau21 = yParams[14]
        self._tau10 = yParams[15]

        self._twoLvlCoeff = yParams[16]
        self._timeRandPhase0 = yParams[17]
        # self._N0 = yParams[18]
        # self._N1 = yParams[19]
        # self._N2 = yParams[20]
        # self._N3 = yParams[21]

        self._E = []  # EAmps

        self._coeffPauli = 1
        self._PrEqs0 = 1.0 #OK
        #self._PrEqs0 = 0.0 #debug

        self._widthPump0 = widthPump0
        self._isUseSoukoulEqs0 = True

    # - - - - - - set_isUseSokouEqs - - - - - - - - -
    def set_isUseSoukoulEqs0(self, b):
        self._isUseSoukoulEqs0 = b

    # - - - - - - set_PrEqs - - - - - - - - -
    def set_PrEqs0(self, d):
        self._PrEqs0 = d

    # - - - - - - set_timeRandPhase0 - - - - - - - - -
    def set_timeRandPhase0(self, d):
        self._timeRandPhase0 = d

    # - - - - - - set_widthPump0 - - - - - - - - -
    def set_widthPump0(self, d):
        self._widthPump0 = d

    # - - - - - - SetParamsDensity - - - - - - - - -
    def SetParamsDensity(self, tau32, tau30, tau21, tau10):
        self._tau32 = tau32
        self._tau30 = tau30
        self._tau21 = tau21
        self._tau10 = tau10

    # - - - - - - SetParamsPolaris - - - - - - - - -
    def SetParamsPolaris(self, gammaA, omegaA, zetaA, gammaB, omegaB, zetaB):
        self._gammaA = gammaA
        self._omegaA = omegaA
        self._zetaA = zetaA
        self._gammaB = gammaB
        self._omegaB = omegaB
        self._zetaB = zetaB

        self._gammaE = gammaA
        self._omegaE = omegaA
        self._zetaE = zetaA
        self._gammaH = gammaB
        self._omegaH = omegaB
        self._zetaH = zetaB

    # - - - - - - OdeDiffEqSyst4Lvl - - - - - - - - -
    def OdeDiffEqSyst4Lvl(self, t, state) -> list:
        # region info P, i
        nVar = 16
        P_aX = state[0]
        P_aY = state[2]
        P_aZ = state[4]

        i_aX = state[1]
        i_aY = state[3]
        i_aZ = state[5]

        P_bX = state[6]
        P_bY = state[8]
        P_bZ = state[10]

        i_bX = state[7]
        i_bY = state[9]
        i_bZ = state[11]
        # endregion

        N0 = state[12]
        N1 = state[13]
        N2 = state[14]
        N3 = state[15]

        Ex = self._E[0]  # field components
        Ey = self._E[1]
        Ez = self._E[2]

        coeffPauli = 1  # E[3] #coeffPauli
        twoLvlCoeff = 1  # E[4] # two level

        self._coeffPauli = coeffPauli
        self._twoLvlCoeff = twoLvlCoeff

        # region info: Equations for P, i
        """                                
                    P_a''+gamA*P_a'+om_a^2*P_a = zetaA*(N3-N1)*E -vectors
                    * convert the eq.2ord. to system:
                    i_a=P_a'
                    i_a'+gamA*i_a+om_a^2*P_a=zetaA*(N3-N1)*E
                    * 
                    P_a'=i_a; -> x,y,z: XDeriv[0,2,4]
                    i_a'=-gamA*i_a-om_a^2*P_a+zetaA*(N3-N1)*E -> x,y,z:  XDeriv[1,3,5]
                    * 
                    P_b'=i_b; -> x,y,z: XDeriv[6,8,10]
                    i_b'=-gbmA*i_b-om_b^2*P_b+zetbA*(N3-N1)*E -> x,y,z:  XDeriv[7,9,11]              
        """
        # endregion

        om_a2 = self._omegaA * self._omegaA
        om_b2 = self._omegaB * self._omegaB

        # region Taflove
        if self._isUseSoukoulEqs0 == False:
            # a
            P_aXPrim = i_aX  # X
            i_aXPrim = (
                -self._gammaA * i_aX - om_a2 * P_aX + self._zetaA * (N2 - N1) * Ex
            )

            P_aYPrim = i_aY  # Y
            i_aYPrim = (
                -self._gammaA * i_aY - om_a2 * P_aY + self._zetaA * (N2 - N1) * Ey
            )

            P_aZPrim = i_aZ  # Z
            i_aZPrim = (
                -self._gammaA * i_aZ - om_a2 * P_aZ + self._zetaA * (N2 - N1) * Ez
            )

            # b
            P_bXPrim = i_bX  # X
            i_bXPrim = (
                -self._gammaB * i_bX - om_b2 * P_bX + self._zetaB * (N3 - N0) * Ex
            )

            P_bYPrim = i_bY  # Y
            i_bYPrim = (
                -self._gammaB * i_bY - om_b2 * P_bY + self._zetaB * (N3 - N0) * Ey
            )

            P_bZPrim = i_bZ  # Z
            i_bZPrim = (
                -self._gammaB * i_bZ - om_b2 * P_bZ + self._zetaB * (N3 - N0) * Ez
            )
        elif self._isUseSoukoulEqs0 == True:
            P_aXPrim = i_aX  # X
            i_aXPrim = (
                -self._gammaA * i_aX - om_a2 * P_aX + self._zetaA * (N2 - N1) * Ex
            )

            P_aYPrim = i_aY  # Y
            i_aYPrim = (
                -self._gammaA * i_aY - om_a2 * P_aY + self._zetaA * (N2 - N1) * Ey
            )

            P_aZPrim = i_aZ  # Z
            i_aZPrim = (
                -self._gammaA * i_aZ - om_a2 * P_aZ + self._zetaA * (N2 - N1) * Ez
            )

            # b
            P_bXPrim = 0  # X
            i_bXPrim = 0

            P_bYPrim = 0  # Y
            i_bYPrim = 0

            P_bZPrim = 0  # Z
            i_bZPrim = 0
        # endregion
        nonlScalProd_Ei_a = -(Ex * i_aX + Ey * i_aY + Ez * i_aZ)
        nonlScalProd_Ei_b = -(Ex * i_bX + Ey * i_bY + Ez * i_bZ)

        # region Taflove
        # if self._isUseSoukoulEqs0 == False: # FDTD, Taflove, 2004
        #     N3Prim = -twoLvlCoeff * N3 * (1 - coeffPauli * N2) / self._tau32 - N3 * (1 - coeffPauli * N0) / self._tau30 + nonlScalProd_Ei_b / (h * self._omegaB)
        #     N2Prim = twoLvlCoeff * (N3 * (1 - coeffPauli * N2) / self._tau32 - N2 * (1 - coeffPauli * N1) / self._tau21 + nonlScalProd_Ei_a / (h * self._omegaA))
        #     N1Prim = twoLvlCoeff * (N2 * (1 - coeffPauli * N1) / self._tau21 - N1 * (1 - coeffPauli * N0) / self._tau10 - nonlScalProd_Ei_a / (h * self._omegaA))
        #     N0Prim = N3 * (1 - coeffPauli * N0) / self._tau30 + twoLvlCoeff * N1 * (1 - coeffPauli * N0) / self._tau10 - nonlScalProd_Ei_b / (h * self._omegaB) #if
        # endregion
        """
        #region info: Equations for N                     
        dN1/dt = N2*(1-N1)/tau21 -N1*(1-N0)/tau10 - (E.dP_a/dt)/(h*_omegaA)
        dN2/dt = N3*(1-N2)/tau32 -N2*(1-N1)/tau21 + (E.dP_a/dt)/(h*_omegaA)
        dN3/dt = -N3*(1-N2)/tau32 -N3*(1-N0)/tau30 - (E.dP_b/dt)/(h*_omegaB)                     
        dN0/dt = N3*(1-N0)/tau30 -N1*(1-N0)/tau10 - (E.dP_b/dt)/(h*_omegaB) 
        #endregion
        """

        if self._isUseSoukoulEqs0 == True:  # Soukoulis, PLR, 2000
            P_r = self._PrEqs0
            w = self._widthPump0
            # pmp = 1 if P_r * (w >= 100 else Pump4Lvl0(t, w))
            pmp = P_r * self.Pump4Lvl0(t, w) #return 1 if w >= 100 else math.exp(-t * t / (w * w))
            tau32, tau30, tau21, tau10 = (
                self._tau32,
                self._tau30,
                self._tau21,
                self._tau10,
            )
            self.SetParamsDensity(tau32, tau30, tau21, tau10)
            N3Prim = pmp * N0 - N3 / tau32
            # x, y, z = state
            h = 1
            N2Prim = N3 / tau32 + nonlScalProd_Ei_a / (h * self._omegaA) - N2 / tau21
            N1Prim = N2 / tau21 - nonlScalProd_Ei_a / (h * self._omegaA) - N1 / tau10
            N0Prim = N1 / tau10 - pmp * N0  # if
                # Soukoulis, 2001, article
                # d N_3/dt = P_r*N_0(t)-N_3(t)/_tau32
                # d N_2/dt = N_3/_tau32 + 1/\hbar\omega_a} * E(t)*d P(t)/dt - N_2/_tau21
                # d N_1/dt = N_2/_tau21 -1/\hbar\omega_a} * E(t)* d P(t)dt  - N_1/_tau10
                # d N_0/dt = N_1/_tau10 - P_r*N_0
        # region system dy_i/dx = F_i(x)
        XDeriv = np.zeros((nVar))

        XDeriv[0] = P_aXPrim
        XDeriv[1] = i_aXPrim
        XDeriv[2] = P_aYPrim
        XDeriv[3] = i_aYPrim
        XDeriv[4] = P_aZPrim
        XDeriv[5] = i_aZPrim

        XDeriv[6] = P_bXPrim
        XDeriv[7] = i_bXPrim
        XDeriv[8] = P_bYPrim
        XDeriv[9] = i_bYPrim
        XDeriv[10] = P_bZPrim
        XDeriv[11] = i_bZPrim
        XDeriv[12] = N0Prim
        XDeriv[13] = N1Prim
        XDeriv[14] = N2Prim
        XDeriv[15] = N3Prim
        # endregion
        return XDeriv

    # - - - - end OdeDiffEqSyst4Lvl
    # - - - - - - Pump4Lvl0 - - - - - - - - -
    def Pump4Lvl0(self, t, w):
        #return 1 if w >= 100 else math.exp(-t * t / (w * w))
        #return math.exp(-t * t / (w * w)) # !!??
        return math.exp(-t / w) # !!??

    # - - - - - - diffEqSystNonlMetamat - - - - - - - - -
    def diffEqSystNonlMetamat(self, t, XValue, E, nVar):
        h = 1
        P_eXPrim = 0
        P_eYPrim = 0
        P_eZPrim = 0
        P_eX = XValue[0]
        P_eY = XValue[2]
        P_eZ = XValue[4]

        i_eXPrim = 0
        i_eYPrim = 0
        i_eZPrim = 0
        i_eX = XValue[1]
        i_eY = XValue[3]
        i_eZ = XValue[5]

        P_hXPrim = 0
        P_hYPrim = 0
        P_hZPrim = 0
        P_hX = XValue[6]
        P_hY = XValue[8]
        P_hZ = XValue[10]

        i_hXPrim = 0
        i_hYPrim = 0
        i_hZPrim = 0
        i_hX = XValue[7]
        i_hY = XValue[9]
        i_hZ = XValue[11]

        N0Prim = 0
        N1Prim = 0
        N2Prim = 0
        N3Prim = 0
        N0 = XValue[12]
        N1 = XValue[13]
        N2 = XValue[14]
        N3 = XValue[15]

        Ex = E[0]
        Ey = E[1]
        Ez = E[2]
        twoLvlCoeff = E[4]  # two level
        Hx = E[5]
        Hy = E[6]
        Hz = E[7]

        # region info: Equations for P, i
        #
        #             * E-field
        #             * P_e''+gamE*P_e'+om_e^2*P_e=zetaE*(N3-N1)*E -vectors
        #             * simplificate to system:
        #             * i_e=P_e'
        #             * i_e'+gamE*i_a+om_e^2*P_e=zetaE*(N3-N1)*E
        #             *
        #             *** P_e'=i_e; -> x,y,z: XDeriv[0,2,4]
        #             *** i_e'=-gamH*i_e-om_e^2*P_e+zetaE*(N3-N1)*E -> x,y,z:  XDeriv[1,3,5]
        #             *
        #             * H-field
        #             * P_h''+gamH*P_h'+om_h^2*P_h=zetaH*H -vectors
        #             * simplificate to system:
        #             * i_h=P_h'
        #             * i_h'+gamH*i_h+om_h^2*P_h=zetaH*H
        #             *
        #             *** P_h'=i_h; -> x,y,z: XDeriv[6,8,10]
        #             *** i_h'=-gamH*i_h-om_h^2*P_h+zetbH*H -> x,y,z:  XDeriv[7,9,11]
        #
        # endregion

        om_e2 = self._omegaA * self._omegaA
        om_h2 = self._omegaB * self._omegaB
        # e
        P_eXPrim = i_eX  # X
        i_eXPrim = -self._gammaE * i_eX - om_e2 * P_eX + self._zetaE * (N2 - N1) * Ex

        P_eYPrim = i_eY  # Y
        i_eYPrim = -self._gammaE * i_eY - om_e2 * P_eY + self._zetaE * (N2 - N1) * Ey

        P_eZPrim = i_eZ  # Z
        i_eZPrim = -self._gammaE * i_eZ - om_e2 * P_eZ + self._zetaE * (N2 - N1) * Ez

        # h
        P_hXPrim = i_hX  # X
        i_hXPrim = -self._gammaH * i_hX - om_h2 * P_hX + self._zetaH * Hx

        P_hYPrim = i_hY  # Y
        i_hYPrim = -self._gammaH * i_hY - om_h2 * P_hY + self._zetaH * Hy

        P_hZPrim = i_hZ  # Z
        i_hZPrim = -self._gammaH * i_hZ - om_h2 * P_hZ + self._zetaH * Hz

        XDeriv = [0 for _ in range(nVar)]

        XDeriv[0] = P_eXPrim
        XDeriv[1] = i_eXPrim
        XDeriv[2] = P_eYPrim
        XDeriv[3] = i_eYPrim
        XDeriv[4] = P_eZPrim
        XDeriv[5] = i_eZPrim

        XDeriv[6] = P_hXPrim
        XDeriv[7] = i_hXPrim
        XDeriv[8] = P_hYPrim
        XDeriv[9] = i_hYPrim
        XDeriv[10] = P_hZPrim
        XDeriv[11] = i_hZPrim

        # region info: Equations for N
        #
        #             * dN1/dt =  N2*(1-N1)/tau21 - (E.dP_e/dt)/(h*_omegaE)
        #             *
        #             * dN2/dt = -N2*(1-N1)/tau21 + (E.dP_e/dt)/(h*_omegaE)
        #             *
        #
        # endregion

        # double nonlScalProd_Ei_e = -(Ex * i_eX + Ey * i_eY + Ez * i_eZ)
        nonlScalProd_Ei_e = Ex * i_eX + Ey * i_eY + Ez * i_eZ

        N3Prim = 0
        N2Prim = -N2 * (1 - N1) / self._tau21 + nonlScalProd_Ei_e / (h * self._omegaE)
        N1Prim = N2 * (1 - N1) / self._tau21 - nonlScalProd_Ei_e / (h * self._omegaE)
        N0Prim = 0

        XDeriv[12] = N0Prim
        XDeriv[13] = N1Prim
        XDeriv[14] = N2Prim
        XDeriv[15] = N3Prim

        return XDeriv  # diffEqSystNonlMetamat

        # region   C#     Jakobian commented

    # - - - - - - dblN1 - - - - - - - - -
    #          private double dblN1(double n1, double n)
    #          {
    #              return n1 <= n ? n1 - n : n1
    #          }
    # - - - - - - Jacobian - - - - - - - - -
    #        public void Jacobian(double t, double[] XValue, double[] E, int nVar, ref double[,] J)
    #        {
    #            int n = J.GetLength(0)
    #
    #            double h = 1
    #            double P_aX = XValue[0], P_aY = XValue[2], P_aZ = XValue[4]
    #            double i_aX = XValue[1], i_aY = XValue[3], i_aZ = XValue[5]
    #            double P_bX = XValue[6], P_bY = XValue[8], P_bZ = XValue[10]
    #            double i_bX = XValue[7], i_bY = XValue[9], i_bZ = XValue[11]
    #            double N0 = XValue[12], N1 = XValue[13], N2 = XValue[14], N3 = XValue[15]
    #
    #            double Ex = E[0], Ey = E[1], Ez = E[2]
    #
    #            double om_a2 = _omegaA * _omegaA
    #            double om_b2 = _omegaB * _omegaB
    #
    #            double nonlScalProd_Ei_a = Ex * i_aX + Ey * i_aY + Ez * i_aZ
    #            double nonlScalProd_Ei_b = Ex * i_bX + Ey * i_bY + Ez * i_bZ
    #
    #            //!!??nonlScalProd_Ei_a = Math.Abs(nonlScalProd_Ei_a); nonlScalProd_Ei_b = Math.Abs(nonlScalProd_Ei_b)
    #
    #            for (int i = 0; i < n; i++)
    #                for (int j = 0; j < n; j++)
    #                    J[i, j] = 0
    #
    #            J[0, 1] = 1
    #            J[1, 0] = -om_a2
    #            J[1, 1] = -_gammaA
    #            J[1, 11] = -_zetaA * Ex
    #            J[1, 12] = _zetaA * Ex
    #            J[2, 3] = 1
    #            J[3, 2] = -om_a2
    #            J[3, 3] = -_gammaA
    #            J[3, 11] = -_zetaA * Ey
    #            J[3, 12] = _zetaA * Ey
    #            J[4, 5] = 1
    #            J[5, 4] = -om_a2
    #            J[5, 5] = -_gammaA
    #            J[5, 11] = -_zetaA * Ez
    #            J[5, 12] = _zetaA * Ez
    #            J[6, 7] = 1
    #            J[7, 6] = -om_b2
    #            J[7, 7] = -_gammaB
    #            J[7, 10] = -_zetaB * Ex
    #            J[7, 13] = _zetaB * Ex
    #            J[8, 9] = 1
    #            J[9, 8] = -om_b2
    #            J[9, 9] = -_gammaB
    #            J[9, 10] = -_zetaB * Ey
    #            J[9, 13] = _zetaB * Ey
    #            J[11, 10] = -_zetaB * Ez
    #            J[11, 13] = _zetaB * Ez
    #            J[12, 7] = -Ex / h / _omegaB
    #            J[12, 9] = -Ey / h / _omegaB
    #            J[12, 10] = -(double)(N3 / _tau30) - (double)(N1 / _tau10)
    #            J[12, 11] = (1 - N0) / _tau10
    #            J[12, 13] = (1 - N0) / _tau30
    #            J[13, 1] = -Ex / h / _omegaA
    #            J[13, 3] = -Ey / h / _omegaA
    #            J[13, 5] = -Ez / h / _omegaA
    #            J[13, 10] = N1 / _tau10
    #            J[13, 11] = -N2 / _tau21 - (1 - N0) / _tau10
    #            J[13, 12] = (1 - N1) / _tau21
    #            J[14, 1] = Ex / h / _omegaA
    #            J[14, 3] = Ey / h / _omegaA
    #            J[14, 5] = Ez / h / _omegaA
    #            J[14, 11] = N2 / _tau21
    #            J[14, 12] = -N3 / _tau32 - (1 - N1) / _tau21
    #            J[14, 13] = (1 - N2) / _tau32
    #            J[15, 7] = Ex / h / _omegaB
    #            J[15, 9] = Ey / h / _omegaB
    #            J[15, 10] = N3 / _tau30
    #            J[15, 12] = N3 / _tau32
    #            J[15, 13] = -(1 - N2) / _tau32 - (1 - N0) / _tau30
    #        }//Jacobian
    # endregion

    # - - - - - - ToString - - - - - - - - -
    def ToString(self):
        sout = (
            f"gammaA = {self._gammaA}, omegaA = {self._omegaA}, zetaA = {self._zetaA}"
            f"\ngammaB = {self._gammaB},omegaB = {self._omegaB}, zetaB = {self._zetaB}"
            f"\ntau32 = {self._tau32}, tau30 = {self._tau30}, tau21 = {self._tau21}"
            f"\ntau10 = {self._tau10}, coeffPauli = {self._coeffPauli}, twoLvlCoeff = {self._twoLvlCoeff}"
            f"\nPrEqs = {self._PrEqs0}, timeRandPhase0 = {self._timeRandPhase0}"
            f"\nisUseSoukoulEqs = {self._isUseSoukoulEqs0}, widthPump0 = {self._widthPump0}"
            # f"\nN2 = {self._N2}, N3 = {self._N3}, N0 = {self._N0}, N1 = {self._N1}"
        )
        return "\n-->" + sout + "\n<---\n"

    # - - - - - - - MainEquation4lvl - - - - - - - -
    def MainEquation4lvl(
        self, vectorE, t0=0, tFin=40, tStepODE=0.01, yInit=[], tol=1e-10
    ):
        t = np.arange(t0, tFin, tStepODE)
        self._E = vectorE
        # tol=1e-10
        result_odeint = odeint(
            self.OdeDiffEqSyst4Lvl, yInit, t, tfirst=True, rtol=tol, atol=tol
        )
        if isinstance(result_odeint, complex):
            print("result_odeint is complex")
        return result_odeint


# - - - - - - - end class Equation4lvl
