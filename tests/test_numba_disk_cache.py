import unittest

from numba.core.caching import NullCache
from numba.core.registry import CPUDispatcher

from gritic import route_smc_numba, sampletools


class NumbaDiskCacheTest(unittest.TestCase):
    def test_every_numba_kernel_disables_the_disk_cache(self):
        modules = (sampletools, route_smc_numba)
        total = 0
        for module in modules:
            kernels = [
                value for value in vars(module).values()
                if isinstance(value, CPUDispatcher)
            ]
            self.assertGreater(len(kernels), 0, msg=module.__name__)
            total += len(kernels)
            for kernel in kernels:
                with self.subTest(module=module.__name__, kernel=kernel.py_func.__name__):
                    self.assertIsInstance(kernel._cache, NullCache)
        self.assertGreater(total, 1)

    def test_every_route_smc_numba_kernel_releases_gil(self):
        kernels = [
            value for value in vars(route_smc_numba).values()
            if isinstance(value, CPUDispatcher)
        ]
        self.assertGreater(len(kernels), 0)
        for kernel in kernels:
            with self.subTest(kernel=kernel.py_func.__name__):
                self.assertTrue(kernel.targetoptions.get('nogil'))


if __name__ == '__main__':
    unittest.main()
