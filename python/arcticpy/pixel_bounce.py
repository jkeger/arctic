import numpy as np


class PixelBounce:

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
        limit of a small signal step. Either can be omitted to set it to zero.
    xi, phi : float
        Alternatively specify the amplitude and angle (radians) of the pair
        (xi_A, K / omega0), where K = xi_v + gamma * xi_A. Using the natural
        frequency keeps this definition meaningful even for overdamping.
        This is the usual sinusoidal phase lag in the undamped limit.
        For omega0 = 0 use xi_A and xi_v directly.
    delta_xi_A : float
        Difference in displacement per electron between the large- and
        small-step limits, xi_A(infinity) - xi_A(0). Set to zero for a
        linear response.
    xi_units : float
        Step in electrons at which the displacement per electron has changed
        by a fraction 1 - exp(-1) of delta_xi_A. Default 8192 electrons.
    """

    def __init__(self, *, gamma=0.0, omega0=None, xi_A=None, xi_v=None,
                 xi=None, phi=None, delta_xi_A=0.0, xi_units=8192.0):
        if omega0 is None:
            omega0 = gamma
        if not np.isfinite([gamma, omega0, delta_xi_A, xi_units]).all():
            raise ValueError("DHO parameters and charge scales must be finite")
        if gamma < 0 or omega0 < 0:
            raise ValueError("gamma and omega0 cannot be negative")
        if xi_units <= 0:
            raise ValueError("xi_units must be positive")

        # Convert the polar coordinates once. Both sets of initial conditions
        # then use exactly the same impulse and difference equation.
        if xi is not None or phi is not None:
            if xi_A is not None or xi_v is not None or xi is None or phi is None:
                raise ValueError("Specify either (xi, phi) or (xi_A, xi_v)")
            if omega0 == 0:
                raise ValueError("For zero natural frequency use xi_A and xi_v")
            xi_A = xi * np.cos(phi)
            # The derivative of the damping envelope contributes -gamma * xi_A.
            xi_v = xi * omega0 * np.sin(phi) - gamma * xi_A

        self.xi_A = 0.0 if xi_A is None else xi_A
        self.xi_v = 0.0 if xi_v is None else xi_v
        if not np.isfinite([self.xi_A, self.xi_v]).all():
            raise ValueError("Initial displacement and velocity must be finite")
        self.gamma = gamma
        self.omega0 = omega0
        self.delta_xi_A = delta_xi_A
        self.xi_units = xi_units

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
        delta = np.asarray(delta, dtype=np.float64)
        if self.delta_xi_A == 0:
            # Linear response. No need to evaluate the exponential.
            J_A = delta * self.xi_A
        else:
            # np.expm1(x) evaluates exp(x) - 1 more accurately when x is close to 0.
            fraction = -np.expm1(-np.abs(delta) / self.xi_units)
            J_A = delta * (self.xi_A + self.delta_xi_A * fraction)

        # J_v is the velocity kick provided by a new charge step, delta.
        # However the true initial velocity is J_v - gamma * J_A,
        # tending to delta * xi_v for small steps.
        kick_per_electron = self.xi_v + self.gamma * self.xi_A
        J_v = delta * kick_per_electron
        return J_A, J_v

        # Earlier power law for reference, with mu = 0 giving a linear impulse.
        # impulse = delta * ( np.abs(delta) / self.xi_units ) ** self.mu
        # phi = self.phi
        # Convert to initial offset and initial velocity form
        # J_A = impulse * np.cos(phi)
        # J_v = impulse * np.sin(phi) * self.omega * epsilon
        # return J_A, J_v

    def perturb_bias(
            self,
            image,
            oversample=None,
            parallel_window_start=0,
            parallel_window_stop=-1,
            serial_window_start=0,
            serial_window_stop=-1,
            verbosity=1
    ):
        """
        Applies pixel bounce to the effective bias level against which an image is
        compared during readout.

        This function is separate from `add_pixel_bounce` to allow the bias to be 
        calculated multiple times (e.g. for multiple pixel bounce classes) and then 
        all added to the same image, so their order has no effect.

        Parameters
        ----------
        image : [[float]]
            The input array of pixel values, assumed to be in units of electrons.

            The first dimension is the "row" (y) index, the second is the "column"
            (x) index. Pixel bounce is only ever added in the x direction (i.e. during
            serial readout for images oriented as usual in ArCTIc).

        oversample : int or None
            Ignored, but reatined for backwards compatibility. The DHO response is now
            analytically exact, rather than the previous (1+omega*epsilon) approximation.
            
        parallel_window_start/stop : int
            First and last row of pixels (in the y direction) to process, for speed.
            Default is to process the entire image.

        serial_window_start/stop : int
            First and last column of pixels (in the x direction) to process, for speed.
            Default is to process the entire image.

        Returns
        -------
        bias : [[float]]
            The output bias image array of pixel values.
        """
        if self.xi_A == 0 and self.xi_v == 0 and self.delta_xi_A == 0:
            return np.zeros(image.shape)

        # Convert before differencing, so falling edges in unsigned images
        # give negative charge steps.
        image = np.asarray(image, dtype=np.float64)

        # Parse inputs needed to process only a subset of the image
        n_y, n_x = image.shape
        if parallel_window_stop == -1: parallel_window_stop = n_y
        if serial_window_stop == -1: serial_window_stop = n_x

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
            omega = self.omega
            coeffA = 2 * np.exp(-self.gamma) * np.cos(omega)
            coeffV = np.exp(-self.gamma) * np.sinc(omega / np.pi)

        # Initialise bias offset voltage, which should settle during prescan
        # of each row
        bias = np.zeros(image.shape)
        bias_im1 = np.zeros(parallel_window_stop - parallel_window_start)
        bias_next = 0.0

        # Read out (a column of) pixels along a row, starting at second pixel (this
        # assumes the first pixel in each row cannot be affected by pixel bounce, as
        # the electronics have been reset and stabilised during prescan).
        for i in range(serial_window_start + 1, serial_window_stop):
            
            # The difference equation only reads the two previous columns,
            # so we can use them directly without copying either one.
            bias_im2 = bias_im1
            bias_im1 = bias[parallel_window_start:parallel_window_stop, i - 1]

            # Calculate the change of charge now at the sense node
            delta = (
                image[parallel_window_start:parallel_window_stop, i] -
                image[parallel_window_start:parallel_window_stop, i - 1]
            )
            
            # What electronic impulse is being experienced?
            J_A, J_v = self.impulse(delta)

            # DHO difference equation, Cieslinski & Ratkiewicz (2005) eqn (43).
            # Set epsilon = 1 pixel period and solve for x[n+2] = bias_i.
            # bias_im1 is x[n+1], multiplied by coeffA = 2 exp(-gamma) cos(omega).
            # bias_im2 is x[n], multiplied by -coeffB = -exp(-2 gamma).
            # In the general form (33), (41), coeffA = 2A and coeffB = -B.
            bias_i = coeffA * bias_im1 - coeffB * bias_im2

            # Eqn (43) describes free motion. We add two terms for the impulses:
            # bias_next completes x[1] from eqn (44) for the PREVIOUS charge step.
            # -J_A is x[0] for the NEW step. The minus sign arises because
            # add_pixel_bounce subtracts this bias from the image.
            bias[parallel_window_start:parallel_window_stop, i] = bias_i + bias_next - J_A

            # For this new step, eqn (44) gives the bias one pixel later:
            # x[1] = (coeffA/2) x[0] + coeffV (x_dot(0) + gamma x[0]),
            # where coeffV = exp(-gamma) sin(omega)/omega for underdamping.
            # Here x[0] = -J_A and x_dot(0) = -J_v + gamma J_A, so
            # x[1] = -(coeffA/2) J_A - coeffV J_v.
            # On the next iteration eqn (43) already contributes -coeffA J_A.
            # Save only the difference needed to recover x[1] exactly.
            bias_next = 0.5 * coeffA * J_A - coeffV * J_v

        return bias

    def add_pixel_bounce(
        self,
        image,
        oversample=None,
        parallel_window_start=0,
        parallel_window_stop=-1,
        serial_window_start=0,
        serial_window_stop=-1,
        verbosity=1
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
            First and last row of pixels (in the y direction) to process, for speed.
            Default is to process the entire image.

        serial_window_start/stop : int
            First and last column of pixels (in the x direction) to process, for speed.
            Default is to process the entire image.

        Returns
        -------
        image : [[float]]
            The output array of pixel values.
        """

        # Correlated double sampling
        image_bounced = np.copy(image).astype(np.double)
        image_bounced -= self.perturb_bias(
            image,
            oversample=oversample,
            parallel_window_start=parallel_window_start,
            parallel_window_stop=parallel_window_stop,
            serial_window_start=serial_window_start,
            serial_window_stop=serial_window_stop,
            verbosity=verbosity,
        )

        return image_bounced

    def remove_pixel_bounce(
        self,
        image,
        n_iterations,
        oversample=None,
		parallel_window_start=0,
        parallel_window_stop=-1,
        serial_window_start=0,
        serial_window_stop=-1,
        verbosity=1,
    ):
        """
        Remove the effect of pixel bounce, by iterating towards an image that, when
        pixel bounce is added to it, recovers the input.
        """
        image = np.copy(image).astype(np.double)
        image_remove_pixel_bounce = np.copy(image).astype(np.double)
        for iteration in range(1, n_iterations + 1):
            if verbosity >= 1:
                print("Iter %d: " % iteration, end="", flush=True)

            # Iteratively add pixel bounce to a model of the corrected image
            image_add_pixel_bounce = self.add_pixel_bounce(
                image_remove_pixel_bounce,
                oversample=oversample,
				parallel_window_start=parallel_window_start,
                parallel_window_stop=parallel_window_stop,
                serial_window_start=serial_window_start,
                serial_window_stop=serial_window_stop,
                verbosity=verbosity,
            )

            # Improve the estimate of the image with pixel bounce removed
            image_remove_pixel_bounce += image - image_add_pixel_bounce

        return image_remove_pixel_bounce


"""
Standalone functions to call the above, but mirroring syntax of add_cti() and remove_cti()
These also enable the processing of several pixel bounces, in serial, in case that ever 
becomes a plausible thing.
"""

def add_pixel_bounce(
    image,
    pixel_bounce_list=None,
    oversample=None,
    parallel_window_start=0,
    parallel_window_stop=-1,
    serial_window_start=0,
    serial_window_stop=-1,
    verbosity=1,
):
    if pixel_bounce_list is None:
        raise Exception("Must provide a list of pixel bounce objects")

    # Idea bias level
    bias = np.zeros(image.shape)

    # Compute bias after it has been perturbed by capacitance with the image signal
    # Apply each pixel bounce capaitance separately, so their order has no effect
    for pixel_bounce in pixel_bounce_list:
        bias += pixel_bounce.perturb_bias(
            image,
            oversample=oversample,
            parallel_window_start=parallel_window_start,
            parallel_window_stop=parallel_window_stop,
            serial_window_start=serial_window_start,
            serial_window_stop=serial_window_stop,
            verbosity=verbosity,
        )

    # The effect of correlated double sampling (avoid overwriting input image)
    image_bounced = np.copy(image).astype(np.double) - bias

    return image_bounced



def remove_pixel_bounce(
    image,
    n_iterations,
    pixel_bounce_list=None,
    oversample=None,
    parallel_window_start=0,
    parallel_window_stop=-1,
    serial_window_start=0,
    serial_window_stop=-1,
    verbosity=1,
):
    if pixel_bounce_list is None:
        raise Exception("Must provide a list of pixel bounce objects")

    # Prepare output array (avoid overwriting input image)
    image_remove_pixel_bounce = np.copy(image).astype(np.double)

    # Iteratively add pixel bounce to a model of the corrected image
    for iteration in range(1, n_iterations + 1):

        if verbosity >= 1: print("Iter %d: " % iteration, end="", flush=True)
        image_add_pixel_bounce = add_pixel_bounce(
            image_remove_pixel_bounce,
            pixel_bounce_list=pixel_bounce_list,
            oversample=oversample,
            parallel_window_start=parallel_window_start,
            parallel_window_stop=parallel_window_stop,
            serial_window_start=serial_window_start,
            serial_window_stop=serial_window_stop,
            verbosity=verbosity,
        )
        
        # Improve the estimate of the image with pixel bounce removed
        image_remove_pixel_bounce += image - image_add_pixel_bounce

    return image_remove_pixel_bounce
