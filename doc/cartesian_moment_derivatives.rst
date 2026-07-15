Ket-centered Cartesian-moment derivatives
===========================================

The following one-electron integral families return derivatives with respect
to Gaussian basis centers (nuclear coordinates), not electronic-coordinate
derivatives::

    int1e_ipr_origj       d <i|q_a|j>       / d R_i,b
    int1e_r_origj_ip      d <i|q_a|j>       / d R_j,b
    int1e_iprr_origj      d <i|q_a q_b|j>   / d R_i,c
    int1e_rr_origj_ip     d <i|q_a q_b|j>   / d R_j,c

Each family provides ``_cart``, ``_sph``, ``_spinor``, and ``_optimizer``
entry points.  Here ``i`` is ``shls[0]``, ``j`` is ``shls[1]``, and
``q = r - R_j``.  Thus ``origj`` follows the center of the second shell passed
to libcint; callers must not infer this from their own bra/ket storage order.

Sign and moving-origin convention
---------------------------------

Libcint's symbolic ``nabla`` is an electronic-coordinate derivative.  A
Gaussian center derivative is its negative, which is why these generator
definitions have an overall factor of ``-1``.  The returned quantities are
the complete center derivatives

.. math::

   \frac{\partial D_a}{\partial R_{i,b}}
     &= -\langle \nabla_b i |q_a|j\rangle,\\
   \frac{\partial D_a}{\partial R_{j,b}}
     &= -\langle i|q_a\nabla_b j\rangle-\delta_{ab}S,\\
   \frac{\partial Q_{ab}}{\partial R_{i,c}}
     &= -\langle \nabla_c i|q_aq_b|j\rangle,\\
   \frac{\partial Q_{ab}}{\partial R_{j,c}}
     &= -\langle i|q_aq_b\nabla_c j\rangle
        -\delta_{ac}D_b-\delta_{bc}D_a.

The signs above use ``nabla = d/dr``.  Equivalently, if ``d_i`` and ``d_j``
denote derivatives of the basis functions with respect to their centers, the
first terms are ``<d_i i|...|j>`` and ``<i|...|d_j j>``.  The ket definitions
place ``nabla`` before ``r`` symbolically.  The generated recurrence therefore
differentiates the complete raised ket polynomial and includes the displayed
moving-origin terms; callers must not add overlap or dipole corrections.

Component layout
----------------

Libcint stores integral-function components in separate contiguous component
blocks.  Within each block the usual shell-pair output layout is used.  The
component index is

.. code-block:: text

    dipole:      component = derivative_direction * 3 + moment_a
    quadrupole:  component = derivative_direction * 9 + moment_a * 3 + moment_b

Thus the derivative direction is the outer (slower) tensor index and the last
moment index is fastest.  Directions use ``x, y, z``.  Dipole moment components
use ``x, y, z`` and quadrupole components use
``xx, xy, xz, yx, yy, yz, zx, zy, zz``.  Logical shapes are therefore
``[3, 3, nao_j, nao_i]`` and ``[3, 9, nao_j, nao_i]`` when the raw C output is
viewed as component blocks; callers may transpose the final two indices to
their preferred ``nao_i, nao_j`` convention.
