import numpy as np
import pyspeckit


def moffat_wings(
    x,
    amplitude,
    shift,
    width,
    beta,
    single_component_flux=False,
    return_components=False,
    return_hyperfine_components=False,
):
    x = np.asarray(x, dtype=float)
    dx = x - shift
    sigma = width

    return amplitude * (1.0 + dx**2 / (2.0 * beta * sigma**2)) ** (-beta)


BETA_FROZEN = 1.8  # From fitting narrow bright profiles with no high-velocity emission


def moffat_wings_frozen(
    x,
    amplitude,
    shift,
    width,
    single_component_flux=False,
    return_components=False,
    return_hyperfine_components=False,
):
    return moffat_wings(x, amplitude, shift, width, BETA_FROZEN)


def gaussian_exp_wings(
    x,
    amplitude,
    shift,
    width,
    wing_scale,
    single_component_flux=False,
    return_components=False,
    return_hyperfine_components=False,
):
    x = np.asarray(x, dtype=float)
    dx = x - shift
    sigma = width
    b = wing_scale

    phi = (sigma / b) ** 2 * (np.sqrt(1.0 + (b * dx / sigma**2) ** 2) - 1.0)
    return amplitude * np.exp(-phi)


def soar_gew_fitter():
    """
    Generator for SOAR SRF fitter class with Gausian+Exponential-Wings model
    """
    myclass = pyspeckit.models.model.SpectralModel(
        gaussian_exp_wings,
        4,
        parnames=["amplitude", "shift", "width", "wing_scale"],
        parlimited=[(False, False), (False, False), (True, False), (True, False)],
        parlimits=[(0, 0), (0, 0), (0, 0), (0, 0)],
        shortvarnames=("A", r"\Delta x", r"\sigma", "b"),
        centroid_par="shift",
        fitunit="km/s",
    )
    myclass.__name__ = "soar-gew"
    return myclass


def soar_moffat_fitter():
    """
    Generator for SOAR SRF fitter class with Moffat profile
    """
    myclass = pyspeckit.models.model.SpectralModel(
        moffat_wings,
        4,
        parnames=["amplitude", "shift", "width", "beta"],
        parlimited=[(False, False), (False, False), (True, False), (True, False)],
        parlimits=[(0, 0), (0, 0), (0, 0), (0, 0)],
        shortvarnames=("A", r"\Delta x", r"\sigma", r"\beta"),
        centroid_par="shift",
        fitunit="km/s",
    )
    myclass.__name__ = "soar-moffat"
    return myclass


class SoarMoffatSpectralModel(pyspeckit.models.model.SpectralModel):
    def parse_3par_guesses(self, guesses):
        guesses = super().parse_3par_guesses(guesses)

        beta = BETA_FROZEN

        # Make sure that the FWHM-to-sigma relation is correct
        gaussian_hwhm = np.sqrt(2.0 * np.log(2.0))
        moffat_hwhm = np.sqrt(2.0 * beta * (2.0 ** (1.0 / beta) - 1.0))

        width_correction = gaussian_hwhm / moffat_hwhm

        # amplitude, shift, width, amplitude, shift, width, ...
        guesses[2::3] = [width * width_correction for width in guesses[2::3]]

        guesses = list(guesses)

        # And make sure we do not stray outside of param bounds
        for i, guess in enumerate(guesses):
            par = self.default_parinfo[i % self.npars]

            if par.limited[0]:
                guesses[i] = max(guess, par.limits[0])

            if par.limited[1]:
                guesses[i] = min(guesses[i], par.limits[1])

        return guesses


def soar_moffat_bfix_fitter(
    shift_limits=(0, 0),
    width_limits=(0, 0),
):
    """
    Generator for SOAR SRF fitter class with Moffat profile at fixed beta parameter

    Optionally specify limits on shift and width of components
    """

    myclass = SoarMoffatSpectralModel(
        moffat_wings_frozen,
        3,
        parnames=["amplitude", "shift", "width"],
        parlimited=[
            (True, False),
            (shift_limits[0] != 0, shift_limits[1] != 0),
            (True, width_limits[1] != 0),
        ],
        parlimits=[(0, 0), shift_limits, width_limits],
        shortvarnames=("A", r"\Delta x", r"\sigma"),
        centroid_par="shift",
        fitunit="km/s",
    )
    myclass.__name__ = "soar"
    return myclass
