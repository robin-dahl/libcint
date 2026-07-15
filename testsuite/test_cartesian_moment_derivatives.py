#!/usr/bin/env python

import ctypes
import os
import unittest

import numpy


ATM_SLOTS = 6
BAS_SLOTS = 8
PTR_ENV_START = 20
ATOM_OF = 0
ANG_OF = 1
NPRIM_OF = 2
NCTR_OF = 3
PTR_EXP = 5
PTR_COEFF = 6
PTR_COORD = 1


class CartesianMomentDerivativeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build_dir = os.environ.get(
            "LIBCINT_BUILD_DIR",
            os.path.abspath(os.path.join(os.path.dirname(__file__), "../build")),
        )
        cls.lib = numpy.ctypeslib.load_library("libcint", build_dir)

        cls.atm = numpy.zeros((2, ATM_SLOTS), dtype=numpy.int32)
        cls.bas = numpy.zeros((2, BAS_SLOTS), dtype=numpy.int32)
        cls.env = numpy.zeros(100, dtype=numpy.double)
        off = PTR_ENV_START
        for atom, coord in enumerate(((0.1, -0.2, 0.3), (0.8, 0.4, -0.5))):
            cls.atm[atom, PTR_COORD] = off
            cls.env[off:off + 3] = coord
            off += 3
        for shell, (atom, angular, exponent) in enumerate(((0, 1, 0.8), (1, 2, 1.1))):
            cls.bas[shell, ATOM_OF] = atom
            cls.bas[shell, ANG_OF] = angular
            cls.bas[shell, NPRIM_OF] = 1
            cls.bas[shell, NCTR_OF] = 1
            cls.bas[shell, PTR_EXP] = off
            cls.env[off] = exponent
            cls.bas[shell, PTR_COEFF] = off + 1
            cls.env[off + 1] = 1.0
            off += 2

    def integral(self, name, ncomp, env, suffix):
        ni = 3
        nj = 5 if suffix == "sph" else 6
        out = numpy.empty((ncomp, nj, ni), dtype=numpy.double)
        fn = getattr(self.lib, "%s_%s" % (name, suffix))
        fn.restype = ctypes.c_size_t
        rc = fn(
            out.ctypes.data_as(ctypes.c_void_p),
            ctypes.c_void_p(),
            (ctypes.c_int * 2)(0, 1),
            self.atm.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(2),
            self.bas.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(2),
            env.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(), ctypes.c_void_p(),
        )
        self.assertNotEqual(rc, 0)
        return out

    def finite_difference(self, value_name, nmoment, atom, suffix):
        step = 1e-5
        result = []
        for direction in range(3):
            plus = self.env.copy()
            minus = self.env.copy()
            coordinate = self.atm[atom, PTR_COORD] + direction
            plus[coordinate] += step
            minus[coordinate] -= step
            result.append((
                self.integral(value_name, nmoment, plus, suffix)
                - self.integral(value_name, nmoment, minus, suffix)
            ) / (2 * step))
        return numpy.asarray(result)

    def test_complete_center_derivatives(self):
        cases = (
            ("int1e_r_origj", "int1e_ipr_origj", "int1e_r_origj_ip", 3),
            ("int1e_rr_origj", "int1e_iprr_origj", "int1e_rr_origj_ip", 9),
        )
        for suffix in ("cart", "sph"):
            for value_name, i_gradient, j_gradient, nmoment in cases:
                for atom, gradient_name in ((0, i_gradient), (1, j_gradient)):
                    reference = self.finite_difference(value_name, nmoment, atom, suffix)
                    generated = self.integral(gradient_name, 3 * nmoment,
                                              self.env, suffix)
                    generated = generated.reshape(reference.shape)
                    numpy.testing.assert_allclose(generated, reference,
                                                  rtol=1e-9, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
