# ver. 311
# from fdtdDrudeDebFdtd_Class_3p.py
from math import pi

from fdtd.grid import (
    Grid,
    curl_H,
    curl_E,
)  # ,SPEED_LIGHT,VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY
from fdtd.constants import mu0, eps0, c  # SPEED_LIGHT,VACUUM_PERMEABILITY
import fdtd.typing_
import matplotlib.pyplot as plt
from fdtd.objects import Object
from fdtd.typing_ import Tensorlike

import fdtd
import fdtd.backend as bd
import numpy as np

from ArchFDTD_17c import (
    ColorPrintG,
    ColorPrintY,
    ColorPrintR,
    ColorPrintC,
    ColorPrintM,
    saveDict,
    readDict,
    ChangeFileName,
)

fdtd.set_backend("numpy")

MU00 = mu0  # VACUUM_PERMEABILITY; #[H/m] magnetic permeability of free space
EPSILON00 = eps0  # VACUUM_PERMITTIVITY #1


# - - - - - - - - - - UseDrudeDispersion- - - - - - - - - - -
def UseDrudeDispersion(permittivityExt, Wp, grid, info):
    ColorPrintY(
        f"\nUseDrudeDispersion, used: {EPSILON00=:.3e}, {MU00=:.3e}, c={(EPSILON00*MU00)**(-0.5):.3e} m/sec\n"
    )
    small = 0  # 1e-12
    small = 1e-5
    drudeSigmaE = small
    drudeGammaE = small

    drudeRelEpsInfin = permittivityExt**2

    drudeOmegaPe = Wp
    tupleESubsystem = drudeSigmaE, drudeOmegaPe, drudeGammaE, drudeRelEpsInfin

    return DrudeObject1(
        tupleE=tupleESubsystem, permittivity=permittivityExt, grid=grid, name=info
    )


# - - - - - -  class DrudeObject1- - - - - - - - - - - - - - - - - - - -
class DrudeObject1(Object):
    """An Drude object takes conductivity and plasmaFrequencyE into account"""

    def __init__(
        self,
        tupleE : tuple, #= (0, 0, 0, 0),
        permittivity #: fdtd.typing_.Tensorlike
        # tupleE,
        # permittivity
        # , conductivity: Tensorlike, plasmaFrequencyE: Tensorlike
        ,
        grid: fdtd.Grid,
        name: str = None,
        nSoucer=1,
    ):
        """
        Args:
            permittivity: permittivity tensor
            conductivity: conductivity tensor (will introduce the loss)
            plasmaFrequencyE: plasmaFrequencyE tensor (will introduce the plasmaFrequencyE)
            name: name of the object (will become available as attribute to the grid)
        """

        self.__dt = grid.time_step
        self.__dx = grid.grid_spacing
        self.__drudeSigmaE = tupleE[0]
        self.__drudeOmegaPE = tupleE[1]
        self.__drudeGammaE = tupleE[2]
        self.__drudeRelEpsInfin = tupleE[3]

        self.__jqp = np.zeros_like(grid.E)  # copy the shape

        super().__init__(permittivity, name)
        conductivity = self.__drudeSigmaE  #!!debug
        self.__conductivity = conductivity

    # - - - - -end init
    def _register_grid(
        self, grid: Grid, x: slice = None, y: slice = None, z: slice = None
    ):
        """Register a grid to the object

        Args:
            grid: the grid to register the object into
            x: the x-location of the object in the grid
            y: the y-location of the object in the grid
            z: the z-location of the object in the grid
        """

        # print(f'{x=},{y=},{z=}')
        super()._register_grid(grid=grid, x=x, y=y, z=z)
        self.__EE1 = bd.zeros((grid.Nx, grid.Ny, grid.Nz, 3))

        [
            self.__dt,
            self.__k,
            self.__beta,
            self.__A,
            self.__Be,
            self.__C,
            self.__coeff,
            self.__ab,
            self.__ce,
            self.__dx,
        ] = self.CalcInitCoeffs()

        self.absorptionDrude_factor = (
            0.5
            * self.grid.courant_number
            * self.inverse_permittivity
            * self.__conductivity
            * self.grid.grid_spacing
            / EPSILON00
        )

    # - - - - - - - - -end  _register_grid
    # - - - - - - - - update_E- - - - - - - - - - - -
    def update_E(self, curl_H):
        """custom update equations for inside the anisotropic object

        Args:
            curl_H: the curl of magnetic field in the grid.

        """
        # Drude update
        loc = (self.x, self.y, self.z)
        self.UpdateDrudeEE(loc, curl_H)  # JJUpdateMetam is included in EEUpdateMetam_E
        self.grid.E[loc] = np.copy(self.__EE1[loc])
        # print(loc)

    # - - - - - - - - -end  update_E
    # - - - - - - - update_H- - - - - - - - - - - - -
    def update_H(self, curl_E):
        """custom update equations for inside the anisotropic object

        Args:
            curl_E: the curl of electric field in the grid.

        """

    # - - - - - - - - -end  update_H
    # - - - - - - get_dx- - - - - - - - - - - - - -
    def get_dx(self):
        return self.grid.grid_spacing

    # - - - - - - - - -end  get_dx
    def CalcInitCoeffs(self):
        # Taflove, p.366, Eq.(9.67), Eq.(9.62)
        # d(D_x)/dt = rot(H)_x -J_x
        epsRelInfin = self.__drudeRelEpsInfin
        sigmaE = self.__drudeSigmaE
        omegaPE = self.__drudeOmegaPE
        gammaE = self.__drudeGammaE

        dx = self.grid.grid_spacing
        dt = self.grid.time_step

        [k, beta] = self.calcTafloveKB_E(omegaPE, gammaE)

        A = sigmaE * dt / (2 * epsRelInfin * EPSILON00)
        Be = dt * beta / (2 * epsRelInfin * EPSILON00)
        C = 2 * dt / (2 * epsRelInfin * EPSILON00)
        # OK with dt!!! See Taflove p.367, Eq.(9.62)

        coeff = 1 + A + Be
        ab = (1 - A - Be) / coeff
        ce = C / coeff / self.get_dx()
        dx = self.get_dx()

        return [dt, k, beta, A, Be, C, coeff, ab, ce, dx]

    # - - - - - - - UpdateDrudeEE- - - - - - - - - - - - -
    def UpdateDrudeEE(self, loc, curl_H):
        # # Taflove, p.366, Eq.(9.67), Eq.(9.62)
        # # d(D_x)/dt = rot(H)_x -J_x

        [dt, k, beta, A, Be, C, coeff, ab, ce, dx] = [
            self.__dt,
            self.__k,
            self.__beta,
            self.__A,
            self.__Be,
            self.__C,
            self.__coeff,
            self.__ab,
            self.__ce,
            self.__dx,
        ]
        # crnt = self.grid.courant_number
        # crnt0=dt/dx
        # invPerm = self.grid.inverse_permittivity[loc]
        # cftn = self.grid.courant_number * self.grid.inverse_permittivity[loc]
        if 1:
            self.__EE1[loc] = ab * self.grid.E[loc]
            # self.__EE1[loc] += SPEED_LIGHT*EPSILON00*ce * (curl_H[loc] - 1*0.5 * (1 + k) * self.__jqp[loc] * dx)
            self.__EE1[loc] += (
                c
                * EPSILON00
                * ce
                * (curl_H[loc] - 1 * 0.5 * (1 + k) * self.__jqp[loc] * dx)
            )

            self.__jqp[loc] *= k
            self.__jqp[loc] += beta * (self.__EE1[loc] + self.grid.E[loc])
            # <--- we need both ee and ee1

            maxEe1 = np.max(self.__EE1)
            minEe1 = np.min(self.__EE1)
            maxE = np.max(self.grid.E)
            minE = np.min(self.grid.E)
            max_jqp = np.max(self.__jqp)
            min_jqp = np.min(self.__jqp)
            tmp = 1
        else:
            self.__EE1[loc] += (
                self.grid.courant_number
                * self.grid.inverse_permittivity[loc]
                * curl_H[loc]
            )

    # - - - - - - - - -end  UpdateDrudeEE
    # - - - - - - - calcTafloveKB_E- - - - - - - - - - - - -
    def calcTafloveKB_E(self, omegaPE, gammaE):
        # Taflove, p.366, Eq.(9.5)
        dt = self.grid.courant_number * self.inverse_permittivity * self.get_dx()
        p1 = gammaE * dt * 0.5
        k = (1 - p1) / (1 + p1)
        beta = omegaPE * omegaPE * EPSILON00 * dt * 0.5 / (1 + p1)
        return [k, beta]


# - - - - - - - - -end  calcTafloveKB_E
# - - - - - - - - -end class DrudeObject1
