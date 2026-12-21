.. _love-and-shida-numbers:

======================
Love and Shida Numbers
======================

When the mass distribution on the surface of the Earth varies, the solid Earth deforms both elastically and inelastically.
This deformation has three distinct components:

1. a vertical (radial) displacement of the surface
2. a horizontal (tangential) displacement of the surface
3. a change in the gravitational potential

The magnitude of each individual component can be characterised by a dimensionless scaling factor :cite:p:`Love:1909eh,Shida:1912dj`.
These factors are collectively known as :term:`Love/Shida Numbers <Love and Shida Numbers>`, and are defined for each :ref:`spherical harmonic degree <spherical-harmonics>`.

.. list-table::
   :header-rows: 1
   :align: center

   * - Symbol
     - Name
   * - :math:`h_l`
     - Love number (vertical)
   * - :math:`k_l`
     - Love number (potential)
   * - :math:`l_l`
     - Shida number (horizontal)

.. _load-love-numbers:

Load Love Numbers
-----------------

Load Love numbers describe the deformation of the solid Earth in response to a change in *surface mass load* :cite:p:`Farrell:1972cm`.
The loading change acts upon the *surface of the Earth* :cite:p:`Wahr:1998hy`.
If the change in surface mass density, :math:`\Delta\sigma(\theta,\phi)`, is expanded into spherical harmonics with coefficients :math:`\Delta\sigma^C_{lm}` and :math:`\Delta\sigma^S_{lm}`, the change in gravitational potential from the load itself is :cite:p:`Wahr:1998hy`:

.. math::
    :label: 2.1
    :name: eq:2.1

    \left\{\begin{matrix}\Delta C_{lm}\\\Delta S_{lm}\end{matrix}\right\}_{load} =
    \frac{3}{a\rho_{ave}(2l+1)}\left\{\begin{matrix}\Delta\sigma^C_{lm}\\\Delta\sigma^S_{lm}\end{matrix}\right\}

where :math:`a` is the average radius of the Earth and :math:`\rho_{ave}` is the average density of the Earth.
The solid Earth yields under the load, which redistributes mass at depth and induces an additional change in potential equal to :math:`k_l` times the potential of the load :cite:p:`Farrell:1972cm,Wahr:1998hy`.
GRACE/GRACE-FO measures the sum of the two contributions:

.. math::
    :label: 2.2
    :name: eq:2.2

    \left\{\begin{matrix}\Delta C_{lm}\\\Delta S_{lm}\end{matrix}\right\} =
    \frac{3(1+k_l)}{a\rho_{ave}(2l+1)}\left\{\begin{matrix}\Delta\sigma^C_{lm}\\\Delta\sigma^S_{lm}\end{matrix}\right\}

Inverting :ref:`Equation 2.2 <eq:2.2>` gives the :ref:`surface mass density <spherical-harmonics>` from the GRACE/GRACE-FO coefficients.

The vertical and horizontal displacements of the Earth's surface due to the load can also be estimated from the GRACE/GRACE-FO coefficients :cite:p:`Wahr:2000ek`:

.. math::
    :label: 2.3
    :name: eq:2.3

    \Delta h(\theta,\phi) &= a\sum_{l=0}^{l_{max}}\sum_{m=0}^l\frac{h_l}{1+k_l}P_{lm}(\cos\theta)\left[\Delta C_{lm}\cos{m\phi} + \Delta S_{lm}\sin{m\phi}\right]\\
    \Delta\mathbf{u}(\theta,\phi) &= a\sum_{l=1}^{l_{max}}\sum_{m=0}^l\frac{l_l}{1+k_l}\nabla\left\{P_{lm}(\cos\theta)\left[\Delta C_{lm}\cos{m\phi} + \Delta S_{lm}\sin{m\phi}\right]\right\}

where :math:`\nabla` is the gradient on the unit sphere.

.. plot:: ./background/load-love-numbers.py
    :show-source-link: False
    :align: center

    Elastic load :term:`Love/Shida numbers <Love and Shida Numbers>` in the center of figure (CF) reference frame.
    :math:`k_l` and :math:`l_l` are both scaled by spherical harmonic degree :math:`l`

Earth Models
------------

Load Love numbers are computed by integrating the equations of motion for a spherically symmetric, non-rotating, elastic and isotropic (SNREI) Earth :cite:p:`Farrell:1972cm`.
The values depend on the radial structure of density and elastic moduli in the reference Earth model :cite:p:`Dziewonski:1981bz`.
At low degrees, the Love numbers are sensitive to the structure of the mantle and core.
At high degrees, the Love numbers are sensitive to the structure of the crust, and approach asymptotic values as :math:`l\rightarrow\infty` :cite:p:`Farrell:1972cm`.

For degrees between the tabulated values, the Love numbers are linearly interpolated :cite:p:`Wahr:1998hy`.

.. caution::

    The Love numbers can be linearly extrapolated past the maximum degree of a model, but use care if extrapolating far beyond a model's maximum degree.

.. _love-reference-frames:

Reference Frames
----------------

The degree one Love numbers depend on the choice of origin for the coordinate system :cite:p:`Farrell:1972cm,Blewitt:2003bz`.
A degree one load shifts the center of mass of the solid Earth relative to the center of mass of the total Earth system, so the degree one deformation can only be defined relative to a chosen reference point :cite:p:`Trupin:1992kp,Blewitt:2003bz`.
Load Love numbers are typically computed in the center of mass of the solid Earth (CE) frame, in which :math:`k_1=0` by definition :cite:p:`Farrell:1972cm`.
The degree one Love numbers in any other frame can be found by subtracting an isomorphic parameter, :math:`\alpha`, from each of the degree one Love numbers :cite:p:`Blewitt:2003bz`:

.. math::
    :label: 2.4
    :name: eq:2.4

    h_1' &= h_1 - \alpha\\
    k_1' &= k_1 - \alpha\\
    l_1' &= l_1 - \alpha

.. list-table:: Isomorphic parameters for degree one reference frames :cite:p:`Blewitt:2003bz`
    :header-rows: 1
    :align: center

    * - Frame
      - Origin
      - :math:`\alpha`
    * - CM
      - Center of mass of the Earth system
      - :math:`1`
    * - CE
      - Center of mass of the solid Earth
      - :math:`0`
    * - CF
      - Center of surface figure
      - :math:`(h_1 + 2l_1)/3`
    * - CH
      - Center of surface height figure
      - :math:`h_1`
    * - CL
      - Center of surface lateral figure
      - :math:`l_1`
