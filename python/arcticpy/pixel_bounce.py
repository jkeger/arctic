from functools import partial
from inspect import signature

import numpy as np


class PixelBounceDHO:

    """
    In flat fields acquired during ground testing of Euclid CCDs, the serial
    overscan shows spurious features that may be a combination of CTI and pixel
    bounce. In particular, the spurious signal dies away over several pixels but
    is not monotonic. An increase between pixels 2 and 3 of the overscan region
    cannot be due to CTI.

    To model pixel bounce, we regard the reference voltage as receiving an
    impulse when the signal voltage changes suddenly, then returning to ground
    as a heavily damped harmonic oscillator. Correlated double sampling then
    produces a spurious, oscillating bias offset in the first few pixels after
    the change in signal.

    Parameters of a damped harmonic oscillator are
    * the natural frequency and damping - both of which presumably depend on
      capacitance between the sampling phase and ground.
    * an initial amplitude and phase of oscillation - which could depend on
      the coupling between the signal and reference voltage, and the clocking time,
      during which the spurious bias might start to oscillate unnoticed.

	This parameterisation assumes that a signed charge step delta launches an  
	image response x(t), with time t in pixel periods. The initial displacement 
	is J_A = x(0). J_v is the initial slope of exp(gamma*t) * x(t). The true
	initial velocity is x'(0). This means the kick is  J_v = x'(0) + gamma * J_A.
	To achieve a constant kick per electron, set 
           xi_v = K - gamma * xi_A  and  delta_xi_v = -gamma * delta_xi_A


    Parameters
    ----------
    gamma : float
        Damping rate per pixel period. Time t is measured in pixel periods.
    omega0 : float
        Natural angular frequency in radians per pixel period, in the absence
        of damping. The default omega0 = gamma gives critical damping for
        positive gamma. Set both to zero for a constant displacement at rest.
    xi_A, xi_v : float
        Initial displacement and true initial velocity per electron in the
        limit of a small signal step, or at abs(delta) = abs(delta_xi_units) for
        the power law. Either can be omitted to set it to zero.
    xi, phi : float
        Alternatively specify the amplitude and angle (radians) of the pair
        (xi_A, K / omega0), where K = xi_v + gamma * xi_A. Using the natural
        frequency keeps this definition meaningful even for overdamping.
        This is the usual sinusoidal phase lag in the undamped limit.
        For omega0 = 0 use xi_A and xi_v directly.

        pyAutofit discovers both pairs of allowed inputs by default. 
        Set the unused pair explicitly, as xi=None, phi=None for Cartesian fits 
        or xi_A=None, xi_v=None for polar fits. Zero is an active value.
    delta_xi_A : float
        Difference in initial displacement per electron between large-step
        and small-step limits, xi_A(infinity) - xi_A(0).
    delta_xi_v : float, optional
        Difference in initial velocity per electron between the large- and
        small-step limits, xi_v(infinity) - xi_v(0).
        For constant initial velocity per electrons, set delta_xi_v = 0
        For constant kick per electron, set delta_xi_v = -gamma * delta_xi_A. 
        The kick per electron is then xi_v + gamma * xi_A, independent of the
        charge step from one pixel to the next.
    delta_xi_units : float
        Size of step in an image that governs the transition from large- to
        small-step nonlinear response. Default 8192 electrons.
    response : "rational", "exponential", "power" or callable
        Nonlinear response to a charge step f(|q|/Q), 
        	where q=delta is the charge step and Q=delta_xi_units
        "rational" (DEFAULT):  f(x) = x/(1+x).
        "exponential": f(x) = 1 - exp(-x)
        "power": f(x) = |x|^mu (requires delta_xi_A = delta_xi_v = 0).
        Or supply a callable f(x) or f(x, mu), with f(0) = 0 and f(infinity) = 1.
        It takes the whole array x once and returns values broadcastable to
        its shape. For example, this could be np.tanh If accepted, mu is passed by keyword, even when zero.
    mu : float, optional
        Power law exponent or parameter passed by keyword to a callable response. 
        For the power law, zero gives a linear impulse.
    """

    def __init__(self, gamma=0.0, omega0=None,
                 xi_A=None, xi_v=None,
                 delta_xi_A=0.0, delta_xi_v=0.0,
                 delta_xi_units=8192.0,
                 response="rational",
                 xi=None, phi=None, mu=0.0):

        # Parse inputs.
        gamma = float(gamma)
        omega0 = gamma if omega0 is None else float(omega0)
        delta_xi_A = float(delta_xi_A)
        delta_xi_v = float(delta_xi_v)
        delta_xi_units = float(delta_xi_units)
        mu = float(mu)
        if not np.isfinite([gamma, omega0, delta_xi_A, delta_xi_v, delta_xi_units, mu]).all():
            raise ValueError("DHO parameters and charge scales must be finite")
        if not callable(response) and response not in ("rational", "exponential", "power"):
            raise ValueError("Use 'rational', 'exponential', 'power' or a response function")
        if delta_xi_units == 0 and (delta_xi_A != 0 or delta_xi_v != 0 or mu != 0):
            raise ValueError("A nonlinear response requires nonzero delta_xi_units")
        if callable(response):
            # Bind mu once, keeping one-argument responses such as np.tanh.
            try:
                signature(response).bind(None, mu=mu)
            except (TypeError, ValueError):
                if mu != 0:
                    raise ValueError("The response must accept mu as a keyword") from None
            else:
                response = partial(response, mu=mu)
        elif response == "power":
            if delta_xi_A != 0 or delta_xi_v != 0:
                raise ValueError("For the power law leave delta_xi_A and delta_xi_v zero")
        elif mu != 0:
            raise ValueError("A nonzero mu requires response='power' or a callable")
        if gamma < 0 or omega0 < 0:
            raise ValueError("gamma and omega0 cannot be negative")

        # Convert input if specified in polar coordinates.
        if xi is not None or phi is not None:
            if xi_A is not None or xi_v is not None or xi is None or phi is None:
                raise ValueError("Specify either (xi, phi) or (xi_A, xi_v)")
            if omega0 == 0:
                raise ValueError("For zero natural frequency use xi_A and xi_v")
            xi, phi = float(xi), float(phi)
            xi_A = xi * np.cos(phi)
            # The derivative of the damping envelope contributes -gamma * xi_A.
            xi_v = xi * omega0 * np.sin(phi) - gamma * xi_A

        # Initialise this instance.
        self.gamma = gamma
        self.omega0 = omega0
        self.xi_A = 0.0 if xi_A is None else float(xi_A)
        self.xi_v = 0.0 if xi_v is None else float(xi_v)
        self.delta_xi_A = delta_xi_A
        self.delta_xi_v = delta_xi_v
        self.delta_xi_units = delta_xi_units
        self.response = response
        self.mu = mu
        if not np.isfinite([self.xi_A, self.xi_v]).all():
            raise ValueError("Initial displacement and velocity must be finite")

    @property
    def omega(self):
        """Angular frequency of the damped oscillations, zero if non-oscillatory."""
        if self.omega0 <= self.gamma:
            return 0.0
        return np.sqrt(self.omega0 - self.gamma) * np.sqrt(self.omega0 + self.gamma)

    @property
    def period(self):
        if self.omega == 0:
            return np.inf
        return 2 * np.pi / self.omega

    def impulse(self, delta):
        """
        The impulse on the electronic bias caused by a change in the signal level
        on the readout node. Return the displacement and kick at the changed pixel.
        """
        # The size of the step sets the coupling. Keep the sign of the step
        # in the impulse, so that reversing a step reverses the response.
        delta = np.asarray(delta, dtype=np.double)

        # With the same fraction f for both initial conditions,
        # J_A = delta * (xi_A + delta_xi_A * f)
        # x'(0) = delta * (xi_v + delta_xi_v * f)
        # Combine their coefficients before evaluating J_v = x'(0) + gamma * J_A.
        kick_per_electron = self.xi_v + self.gamma * self.xi_A
        delta_kick = self.delta_xi_v + self.gamma * self.delta_xi_A
        mu = getattr(self, "mu", 0.0)  # Models saved before the power law have no mu.
        if self.delta_xi_A == 0 and delta_kick == 0 and mu == 0:
            # Linear response. No need to evaluate a charge-dependent function.
            return delta * self.xi_A, delta * kick_per_electron

        # We are about to modify delta, so create a private copy to avoid 
        # overwriting the input array.
        f_of_delta = np.asarray(np.abs(delta))
        if self.response == "power":
            # Scale the signed step for both initial conditions. A zero step in
            # the overscan gives no impulse, even when mu is negative.
            f_of_delta /= abs(self.delta_xi_units)
            np.power(f_of_delta, mu, out=f_of_delta, where=f_of_delta != 0)
            f_of_delta *= delta
            return f_of_delta * self.xi_A, f_of_delta * kick_per_electron
        elif self.response == "exponential":
            # np.expm1(x) evaluates exp(x) - 1 more accurately when x is close to 0.
            f_of_delta /= -self.delta_xi_units
            np.expm1(f_of_delta, out=f_of_delta)
            f_of_delta *= -1
        elif self.response == "rational":
            if self.delta_xi_units < 0 and np.any(f_of_delta == -self.delta_xi_units):
                raise ValueError("The rational response is undefined at abs(delta) = -delta_xi_units")
            f_of_delta /= self.delta_xi_units + f_of_delta
        else:
            f_of_delta[...] = self.response(f_of_delta / self.delta_xi_units)

        J_A = self.delta_xi_A * f_of_delta
        J_A += self.xi_A
        J_A *= delta

        # J_v is the velocity kick provided by a new charge step, delta.
        # However the true initial velocity is J_v - gamma * J_A,
        # tending to delta * xi_v for small steps.
        if delta_kick == 0:
            J_v = delta * kick_per_electron
        else:
            J_v = f_of_delta  # Reuse the buffer now that J_A is complete.
            J_v *= delta_kick
            J_v += kick_per_electron
            J_v *= delta
        return J_A, J_v

        # Earlier power law for reference, with mu = 0 giving a linear impulse.
        # impulse = delta * np.abs(delta / self.delta_xi_units) ** self.mu
        # phi = self.phi
        # Convert to initial offset and initial velocity form
        # J_A = impulse * np.cos(phi)
        # J_v = impulse * np.sin(phi) * self.omega * epsilon
        # return J_A, J_v

    # SHE_ArCTIC calls the same calculation by this name with keyword windows.
    def bias_from(
            self,
            image,
            parallel_window_start=0,
            parallel_window_stop=-1,
            serial_window_start=0,
            serial_window_stop=-1,
            verbosity=1,
            oversample=None,
    ):
        """
        Applies pixel bounce to the effective bias level against which an image is
        compared during readout.

        This function is separate from `bounced_image_from` to allow the bias to be
        calculated multiple times (e.g. for multiple pixel bounce classes) and then
        all added to the same image, so their order has no effect.

        Parameters
        ----------
        image : [[float]]
            The input array of pixel values, assumed to be in units of electrons.

            The first dimension is the "row" (y) index, the second is the "column"
            (x) index. Pixel bounce is only ever added in the x direction (ie during
            serial readout for images oriented as usual in ArCTIc).

        parallel_window_start/stop : int
            First row and exclusive stop in the y direction. -1 includes the last row.
            Default is to process the entire image.

        serial_window_start/stop : int
            First column and exclusive stop in the x direction. -1 includes the last column.
            Default is to process the entire image.

        oversample : int or None
            Ignored. The exact DHO response is sampled once per pixel period.

        Returns
        -------
        bias : [[float]]
            A full-sized double-precision NumPy array, zero outside the window.
        """
        # Initialise bias offset voltage, which should settle to zero during prescan
        # of each row and stay there (but doesn't)
        bias = np.zeros_like(image, dtype=np.double)
        
        # If pixel bounce has zero amplitude, things are easy.
        if (self.xi_A == 0 and self.xi_v == 0 and self.delta_xi_A == 0
                and self.delta_xi_v == 0 and type(self).impulse is PixelBounceDHO.impulse):
            return bias

        # Parse inputs needed to process only a subset of the image.
        # The views retain any astropy image units in the full arrays.
        rows = _window_slice(parallel_window_start, parallel_window_stop)
        cols = _window_slice(serial_window_start, serial_window_stop)
        image_view = np.asarray(image)[rows, cols]
        bias_view = np.asarray(bias)[rows, cols]

        # Pre-calculate the DHO coefficients for one pixel period, eqns (41)-(44) of
        # Cieslinski & Ratkiewicz (2005) https://arxiv.org/abs/physics/0507182
        # coeffA and coeffB propagate the previous two displacements.
        # For the underdamped oscillator (see equation 43):
        # coeffA = 2 exp(-gamma) cos(omega)
        # coeffB = exp(-2 gamma)
        # coeffV converts a new kick to its displacement one pixel period later.
        # coeffV = exp(-gamma) sin(omega) / omega  (see equation 44).
        coeffB = np.exp(-2 * self.gamma)
        if self.gamma > self.omega0:
            # Overdamped. The two decay rates are gamma - k and gamma + k.
            # Calculate their separation 2*k directly for accuracy near critical damping.
            two_k = 2 * np.sqrt(self.gamma - self.omega0) * np.sqrt(self.gamma + self.omega0)
            gamma_plus_k = self.gamma + 0.5 * two_k
            # The rates multiply to omega0**2. This avoids subtracting near equals.
            gamma_minus_k = self.omega0 * (self.omega0 / gamma_plus_k)

            # Fraction of the slow mode remaining after one pixel period.
            # The fast mode retains exp(-gamma_plus_k) = slow_decay_per_pixel * exp(-two_k).
            slow_decay_per_pixel = np.exp(-gamma_minus_k)
            coeffA = slow_decay_per_pixel * (1 + np.exp(-two_k))
            coeffV = slow_decay_per_pixel * (-np.expm1(-two_k)) / two_k
        else:
            # Underdamped or critical. np.sinc(omega/pi) is sin(omega)/omega
            # and is exactly 1 at critical damping, when omega = 0.
            decay_per_pixel = np.exp(-self.gamma)
            coeffA = 2 * decay_per_pixel * np.cos(self.omega)
            coeffV = decay_per_pixel * np.sinc(self.omega / np.pi)        
        
        # The change at the sense node on reading pixel i is delta[:, i - 1].
        # Convert to float before differencing, so falling edges in unsigned 
        # images give negative charge steps, then calculate the impulses.
        delta = np.diff(image_view.astype(np.double, copy=False), axis=1)
        J_A, J_v = self.impulse(delta)
        del delta

        # Eqn (43) describes free motion. First put both impulse terms into
        # the output array, then add the free motion as we read out each row.
        # The first pixel is unaffected, as the electronics have been reset
        # and stabilised during prescan. Each new step starts at x[0] = -J_A.
        # The minus sign arises because add_pixel_bounce subtracts this bias.
        bias_view[:, 1:] = -J_A

        # For each step, eqn (44) gives the bias one pixel later:
        # x[1] = (coeffA/2) x[0] + coeffV (x_dot(0) + gamma x[0]),
        # where coeffV = exp(-gamma) sin(omega)/omega for underdamping.
        # Here x[0] = -J_A and x_dot(0) = -J_v + gamma J_A, so
        # x[1] = -(coeffA/2) J_A - coeffV J_v.
        # Eqn (43) already contributes -coeffA J_A at the next pixel.
        # Add only the difference, shifted one column to the right.
        # The last step has no next pixel inside the window.
        bias_view[:, 2:] += 0.5 * coeffA * J_A[:, :-1] - coeffV * J_v[:, :-1]
        del J_A, J_v  # Free memory (each 34MB for a 2048x2048 pixel array)

        # Speed optimisation - create another view into the view
        if len(bias_view) <= 10:
        	# For small windows, native python float arithmetic avoids 
        	# NumPy array operations.
            coeffA, coeffB = float(coeffA), float(coeffB)
            bias_view_view = map(memoryview, bias_view)
        else:
        	# For large windows, Numpy arrays are faster, but column-first
            bias_view_view = (bias_view.T,)

        # Only the free motion depends on previous results. The first two
        # pixels already have their final values (zero and the first -J_A).
        for bias_columns_view in bias_view_view:
            for i in range(2, bias_view.shape[1]):
                bias_im2 = bias_columns_view[i - 2]
                bias_im1 = bias_columns_view[i - 1]

                # DHO difference equation, Cieslinski & Ratkiewicz (2005) eqn (43).
                # Set epsilon = 1 pixel period and solve for x[n+2] = bias_i.
                # bias_im1 is x[n+1], multiplied by coeffA = 2 exp(-gamma) cos(omega).
                # bias_im2 is x[n], multiplied by -coeffB = -exp(-2 gamma).
                # In the general form (33), (41), coeffA = 2A and coeffB = -B.
                bias_i = coeffA * bias_im1 - coeffB * bias_im2
                bias_columns_view[i] += bias_i

        return bias

    def bounced_image_from(
        self,
        image,
        parallel_window_start=0,
        parallel_window_stop=-1,
        serial_window_start=0,
        serial_window_stop=-1,
        verbosity=1,
        oversample=None,
    ):
        """
        Add pixel bounce to an image, modelled as Damped Harmonic Oscillations (DHO)
        in a CCD's reference voltage, driven by sudden changes in the signal. This
        creates spurious features in the serial (same row) direction away from any
        gradient in the image.

        Parameters
        ----------
        image : [[float]]
            The input array of pixel values, assumed to be in units of electrons.

            The first dimension is the "row" (y) index, the second is the "column"
            (x) index. Pixel bounce is only ever added in the x direction (ie during
            serial readout for images oriented as usual in ArCTIc).

        parallel_window_start/stop : int
            First row and exclusive stop in the y direction. -1 includes the last row.
            Default is to process the entire image.

        serial_window_start/stop : int
            First column and exclusive stop in the x direction. -1 includes the last column.
            Default is to process the entire image.

        oversample : int or None
            Ignored. The exact DHO response is sampled once per pixel period.

        Returns
        -------
        image : [[float]]
            A new double-precision NumPy array. The input is untouched.
        """
        # Correlated double sampling
        return add_pixel_bounce(
            image,
            pixel_bounce_list=[self],
            parallel_window_start=parallel_window_start,
            parallel_window_stop=parallel_window_stop,
            serial_window_start=serial_window_start,
            serial_window_stop=serial_window_stop,
            verbosity=verbosity,
            oversample=oversample,
        )


class PixelBounce(PixelBounceDHO):
    """
    Wrapper for backwards compatibility with linear pixel bounce class
    used by SHE_ArCTIC v8.4 for Euclid DR2.

    kA and kv specify the extrapolated displacement and velocity per electron.
    gamma is the damping rate per pixel.
    omega (not omega0 as in PixelBounceDHO) is the damped angular frequency
    in radians per pixel, so omega=0 gives omega0=gamma.
    """

    def __init__(self, kA=0.0, kv=0.0, gamma=1.0, omega=1.0):
        # Backwards compatibility with SHE_ArCTIC v8.4 used for Euclid DR2.
        kA, kv, gamma, omega = map(float, (kA, kv, gamma, omega))
        if not np.isfinite([kA, kv, gamma, omega]).all():
            raise ValueError("kA, kv, gamma and omega must be finite")
        if gamma < 0 or omega < 0:
            raise ValueError("gamma and omega cannot be negative")
        self.kA = kA
        self.kv = kv

        # SHE advances two previous bias samples before recording pixel 0.
        # Match pixels 0 and 1, reversing the sign for the image response.
        decay = np.exp(-gamma)
        coeffA = 2 * decay * np.cos(omega)
        coeffB = np.exp(-2 * gamma)
        coeffV = decay * np.sinc(omega / np.pi)
        u = self.kA - self.kv
        xi_A = coeffB * (self.kA - 2 * self.kv) - coeffA * u
        kick = coeffB * u + 0.5 * coeffA * xi_A
        # At nonzero multiples of pi, velocity cannot affect the samples.
        if coeffV == 0 or (omega > 0 and omega % np.pi == 0):
            if kick != 0:
                raise ValueError("No equivalent initial velocity at this frequency")
            xi_v = -gamma * xi_A
        else:
            xi_v = kick / coeffV - gamma * xi_A

        super().__init__(gamma=gamma, omega0=np.hypot(gamma, omega),
                         xi_A=xi_A, xi_v=xi_v)
        self._omega = omega

    @property
    def omega(self):
        """Preserve the supplied damped frequency even near critical damping."""
        return self._omega


class PixelBounceExp(PixelBounceDHO):
    """Two signed exponential responses to the same charge step.

    For d = new charge - previous charge, q = abs(d) in electrons, each
    component adds d * (B + dB*q/(Q + q)) * exp(-n/tau) to the image.
    n = 0 is the changed pixel. tau is measured in pixel periods, Q in
    electrons. B and B + dB are the small- and large-step limits per
    electron. Each mode has its own Q.

    For a negative fast and positive slow response on a rising step,
    choose B_f and B_f + dB_f <= 0, B_s and B_s + dB_s >= 0. The signs
    reverse on a falling step. These are optional constraints on the fit.
    Equal lifetimes are allowed and give a single exponential.

    Arguments follow the order of the two-decay fit. A separate long
    decay or DC pedestal is not included in the pair. Use the eight
    arguments below to change the response. The inherited DHO parameters
    describe its limits. There is no common delta_xi_units for unequal Qs.
    """

    def __init__(self, tau_f, tau_s, Q_f=8192.0, Q_s=8192.0,
                 B_f=0.0, dB_f=0.0, B_s=0.0, dB_s=0.0):
        self.tau_f, self.tau_s = float(tau_f), float(tau_s)
        self.Q_f, self.Q_s = float(Q_f), float(Q_s)
        self.B_f, self.dB_f = float(B_f), float(dB_f)
        self.B_s, self.dB_s = float(B_s), float(dB_s)
        scales = (self.tau_f, self.tau_s, self.Q_f, self.Q_s)
        if not np.isfinite(scales).all() or min(scales) <= 0:
            raise ValueError("Both lifetimes and charge scales must be finite and positive")
        if not np.isfinite([self.B_f, self.dB_f, self.B_s, self.dB_s]).all():
            raise ValueError("Exponential amplitudes must be finite")

        # The poles are -r_f and -r_s. Match x(0) and x'(0) at both
        # amplitude limits. The two intermediate responses need separate Qs.
        r_f, r_s = 1.0 / self.tau_f, 1.0 / self.tau_s
        gamma = 0.5 * (r_f + r_s)
        omega0 = gamma if r_f == r_s else min(gamma, np.sqrt(r_f) * np.sqrt(r_s))
        super().__init__(gamma=gamma, omega0=omega0,
                         xi_A=self.B_f + self.B_s, xi_v=-r_f * self.B_f - r_s * self.B_s,
                         delta_xi_A=self.dB_f + self.dB_s,
                         delta_xi_v=-r_f * self.dB_f - r_s * self.dB_s)
        self.delta_xi_units = self.Q_f if self.Q_f == self.Q_s else None

    def impulse(self, delta):
        """Return the displacement and kick of the two decays at the changed pixel."""
        delta = np.asarray(delta, dtype=np.double)
        q = np.abs(delta)
        fast = delta * (self.B_f + self.dB_f * (q / (self.Q_f + q)))
        slow = delta * (self.B_s + self.dB_s * (q / (self.Q_s + q)))

        # J_v = gamma * (fast + slow) - r_f * fast - r_s * slow.
        # Equal lifetimes give zero kick and a single exponential decay.
        J_A = fast + slow
        J_v = 0.5 * (1.0 / self.tau_s - 1.0 / self.tau_f) * (fast - slow)
        return J_A, J_v


def _window_slice(start, stop):
    # In ArCTIc's C++ stop=-1 includes the last pixel; in python stop=None does that.
    return slice(start, None if stop == -1 else stop)


"""
Standalone functions to add/remove PB, mirroring syntax of add_cti() and remove_cti()
These also enable the processing of several pixel bounces simultaneously.
"""
def add_pixel_bounce(
    image,
    pixel_bounce_list=None,
    parallel_window_start=0,
    parallel_window_stop=-1,
    serial_window_start=0,
    serial_window_stop=-1,
    verbosity=1,
    oversample=None,
):
    if pixel_bounce_list is None:
        raise Exception("Must provide a list of pixel bounce objects")

    # Make one full copy of the input image, to provide the output
    image_bounced = image.astype(np.double)
    
    # Only process the bias for requested pixels.
    rows = _window_slice(parallel_window_start, parallel_window_stop)
    cols = _window_slice(serial_window_start, serial_window_stop)
    image_view = np.asarray(image)[rows, cols]
    image_bounced_view = np.asarray(image_bounced)[rows, cols]

    # Compute each bias from the same input, before any pixel bounce is added.
    for pixel_bounce in pixel_bounce_list:
        image_bounced_view -= pixel_bounce.bias_from(
            image_view, verbosity=verbosity, oversample=oversample
        )

    return image_bounced


def remove_pixel_bounce(
    image,
    n_iterations,
    pixel_bounce_list=None,
    parallel_window_start=0,
    parallel_window_stop=-1,
    serial_window_start=0,
    serial_window_stop=-1,
    verbosity=1,
    oversample=None,
):
    if pixel_bounce_list is None:
        raise Exception("Must provide a list of pixel bounce objects")

    # Convert a list to a tuple (which can include more than two entries)
    # because they need to be iterated over n_iterations times by a generator, 
    # and a list gets exhausted after the first pass.
    pixel_bounce_list = tuple(pixel_bounce_list)

    # Make one full copy of the input image, to provide the output
    image_unbounced = image.astype(np.double)
    
    # Only process the requested pixels.
    rows = _window_slice(parallel_window_start, parallel_window_stop)
    cols = _window_slice(serial_window_start, serial_window_stop)
    image_view = np.asarray(image)[rows, cols]
    image_unbounced_view = np.asarray(image_unbounced)[rows, cols]

    # Iteratively add pixel bounce to a model of the corrected image
    for iteration in range(1, n_iterations + 1): # This is the generator

        if verbosity >= 1: print("Iter %d: " % iteration, end="", flush=True)
        # The views already span the requested window.
        image_unbounced_view -= add_pixel_bounce(
            image_unbounced_view,
            pixel_bounce_list=pixel_bounce_list,
            verbosity=verbosity,
            oversample=oversample,
        )
        image_unbounced_view += image_view

    return image_unbounced
