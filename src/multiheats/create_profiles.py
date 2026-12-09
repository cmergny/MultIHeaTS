"""
Manually create a surface profile to suit your needs.
(i.e.) spaces, times, density, thermic capacity, conductivity, heat source.
"""

# IMPORTS
import numpy as np


class Profile:
    """
    Surface profile used by the termal model.
    You may change properties directly in the code.

    """

    def __init__(
        self,
        nx: int,
        eps: float,
        xmin: float,
        xmax: float,
        power: float = 1,
        lat: float | None = None,
        long: float | None = None,
    ):
        """
        Initialize profile
        lat/long only necessary when importing data
        """
        self.nx: int = nx  # Nbr of grid points
        self.eps: float = eps  # Emissivity
        # Optional
        self.qheat: np.ndarray[tuple[int], np.dtype[np.float64]] = np.full(
            self.nx, 0, dtype=np.float64
        )  # Heat source terms
        self.long: float | None = long  # Longitude
        # Even or Uneven depths array
        self.spaces: np.ndarray[tuple[int], np.dtype[np.float64]] = np.linspace(
            xmin, xmax ** (1 / power), self.nx, dtype=np.float64
        ) ** (power)

        # Not initialized
        self.temp: np.ndarray[tuple[int], np.dtype[np.float64]] | None = None

    def monolayer_prof(self, cond: float, rho: float, cp: float):
        """
        Generate an monolayered surface profile.
        PARAMS:
            cond - Conductivity (W.m-1.K-2)
            rho - Density (kg,m-3)
            cp - Heat capacity (J.kg-1.K-1)
        """
        self.cond: np.ndarray[tuple[int], np.dtype[np.float64]] = np.full(
            self.nx, cond, dtype=np.float64
        )
        self.rho: np.ndarray[tuple[int], np.dtype[np.float64]] = np.full(
            self.nx, rho, dtype=np.float64
        )
        self.cp: np.ndarray[tuple[int], np.dtype[np.float64]] = np.full(
            self.nx, cp, dtype=np.float64
        )
        self.interf = 0

    def bilayer_prof(
        self,
        cond_top: float,
        rho_top: float,
        cp_top: float,
        cond_bot: float,
        rho_bot: float,
        cp_bot: float,
        interface: float,
        transition: float = 2e-3,
    ):
        """
        Generate an bilayered surface profile.
        PARAMS:
            interface - in meters, controls the thickness of the top layer. (must be > xf)
            transition - thickness of the smooth transition between the top and bottom layer.
        """
        self.cond = bilayer(self.spaces, cond_top, cond_bot, interface, transition)
        self.rho = bilayer(self.spaces, rho_top, rho_bot, interface, transition)
        self.cp = bilayer(self.spaces, cp_top, cp_bot, interface, transition)
        self.interf = interface

    def thermal_skin(self, period: float):
        """delta = (2*alpha/omega)**1/2"""
        omega = 2 * np.pi / period
        alpha = self.cond / self.rho / self.cp
        self.skin = np.sqrt(2 * alpha / omega)
        return self.skin

    def stability_number(self, dt: float):
        """Compute r = alpha dt/dx^2"""
        dx = np.min(np.diff(self.spaces))
        alpha = np.min(self.cond / self.rho / self.cp)
        return alpha * dt / dx**2

    def compute_inertia(self):
        return np.sqrt(self.cond * self.cp * self.rho)


def bilayer(
    x: np.ndarray[tuple[int], np.dtype[np.float64]],
    start: float,
    end: float,
    inter: float,
    transition: float = 1,
):
    """
    Returns a bilayer profile (array) with a smooth
    transition (tanh) between a 'start' and 'end' values
    located depth 'inter' and of thickness 'transition'.
    PARAMS:
        x - array representing the space discretisation.
        transition - in meters, thickness of the transition bw top and bot.
    """
    xprime = (x - inter) / np.max(x) * 1 / transition
    res = (start + end) / 2 + (end - start) / 2 * np.tanh(xprime)
    return res
