"""Check the unit-width planar annulus eigenfrequencies in range.md."""

import ctypes
import ctypes.util
import math
import sys


def cylindrical_functions():
    windows = sys.platform == "win32"
    library = ctypes.CDLL("msvcrt" if windows else ctypes.util.find_library("m"))
    result = []
    for name in ("j0", "y0"):
        function = getattr(library, ("_" if windows else "") + name)
        function.argtypes = [ctypes.c_double]
        function.restype = ctypes.c_double
        result.append(function)
    return result


def main():
    j0, y0 = cylindrical_functions()
    disk_root = 2.4048255576957728
    previous = disk_root
    print("inner radius   unit-width first eigenfrequency")
    for radius in (1e-12, 1e-6, 0.001, 0.05, 0.5, 1.0, 10.0, 100.0):
        def residual(k):
            outer = k * (radius + 1.0)
            inner = k * radius
            return j0(inner) * y0(outer) - y0(inner) * j0(outer)

        low, high = disk_root, math.pi
        assert residual(low) > 0 and residual(high) < 0
        for _ in range(55):
            center = (low + high) / 2
            if residual(center) > 0:
                low = center
            else:
                high = center
        frequency = (low + high) / 2
        assert previous < frequency < math.pi
        assert frequency**2 >= math.pi**2 - 1.0 / (4 * radius**2) - 1e-10
        print(f"{radius:12g}   {frequency:.10f}")
        previous = frequency


if __name__ == "__main__":
    main()
