# -*- coding: utf-8 -*-
#
# example exs_own_element
# ----------------------------------------------------------------
# PURPOSE
#     Template for writing your own element: a 4 node heat flow
#     element. Write the missing lines and run the script. The
#     checker tells if Ke behaves like an element.
# ----------------------------------------------------------------

# ----- Import necessary modules ---------------------------------

import numpy as np
import calfem.core as cfc
import calfem.check as cfck

# ----- Your element ---------------------------------------------


def flow_element(ex, ey, ep, D):
    t, ir = ep
    coords = np.array([ex, ey]).T   # one row [x, y] for each node

    Ke = np.zeros((4, 4))

    for xsi, eta, w in cfc.gauss_points(ir, dim=2):
        # N is 1 x 4. dNr is 2 x 4, with the derivatives of N with
        # respect to xsi in the first row and eta in the second
        N, dNr = cfc.shape2i4(xsi, eta)

        # Write: the Jacobian JT and its determinant detJ

        # Write: B, the derivatives of N with respect to x and y

        # Write: add the contribution of this Gauss point to Ke

    return Ke


# ----- Check the element ----------------------------------------

# A skewed element and a thickness that is not 1. In a square with
# side 2 and thickness 1 many mistakes can not be seen

ex = [0, 2, 3, 0]
ey = [0, 0, 2, 2]
t = 0.5
D = np.array([
    [4, 1],
    [1, 3]
])

# All weights are 1 when ir = 2, so ir = 3 is also needed

for ir in [2, 3]:
    print("ir =", ir)
    Ke = flow_element(ex, ey, [t, ir], D)
    cfck.check_element(Ke, ex, ey, D, t)
    print()
