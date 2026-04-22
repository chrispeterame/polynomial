import unittest
import cmath
import math
from polynomial_solver import PolynomialSolver


class TestPolynomialSolver(unittest.TestCase):
    """多项式求解器测试类"""
    
    def assertRootsEqual(self, expected_roots, actual_roots, tolerance=1e-6):
        """验证根是否相等（考虑顺序和数值误差）"""
        self.assertEqual(len(expected_roots), len(actual_roots), 
                         f"根的数量不匹配：期望 {len(expected_roots)} 个，实际 {len(actual_roots)} 个")
        
        for expected in expected_roots:
            found = False
            for actual in actual_roots:
                if abs(expected - actual) < tolerance:
                    found = True
                    break
            self.assertTrue(found, f"未找到期望的根 {expected}，实际根为 {actual_roots}")
    
    def assertAllRootsCloseTo(self, target: complex, actual_roots, tolerance=1e-6):
        """验证所有根都接近某个目标值（用于重根测试）"""
        for i, root in enumerate(actual_roots):
            distance = abs(root - target)
            self.assertTrue(distance < tolerance, 
                           f"根 {i+1}: {root} 与目标 {target} 的距离 {distance} 超过容差 {tolerance}")
    
    def test_linear_polynomial(self):
        """测试一次多项式"""
        coefficients = [2, 4]
        expected_roots = [complex(-2)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_quadratic_polynomial_real_roots(self):
        """测试二次多项式 - 实根"""
        coefficients = [1, -3, 2]
        expected_roots = [complex(1), complex(2)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_quadratic_polynomial_complex_roots(self):
        """测试二次多项式 - 复根"""
        coefficients = [1, 2, 2]
        expected_roots = [complex(-1, 1), complex(-1, -1)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_quadratic_polynomial_double_root(self):
        """测试二次多项式 - 重根"""
        coefficients = [1, -4, 4]
        expected_roots = [complex(2), complex(2)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(len(roots), 2)
        for root in roots:
            self.assertAlmostEqual(root.real, 2, places=6)
            self.assertAlmostEqual(root.imag, 0, places=6)
    
    def test_cubic_polynomial(self):
        """测试三次多项式"""
        coefficients = [1, -6, 11, -6]
        expected_roots = [complex(1), complex(2), complex(3)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_cubic_polynomial_one_root(self):
        """测试三次多项式 - 一个实根，两个复根"""
        coefficients = [1, 0, 0, 1]
        expected_roots = [complex(-1), complex(0.5, math.sqrt(3)/2), complex(0.5, -math.sqrt(3)/2)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_cubic_triple_root(self):
        """测试三次多项式 - 三重根"""
        coefficients = [1, -3, 3, -1]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(len(roots), 3)
        self.assertAllRootsCloseTo(complex(1), roots, tolerance=1e-6)
    
    def test_quartic_polynomial(self):
        """测试四次多项式"""
        coefficients = [1, -10, 35, -50, 24]
        expected_roots = [complex(1), complex(2), complex(3), complex(4)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_quartic_polynomial_complex_roots(self):
        """测试四次多项式 - 复根"""
        coefficients = [1, 0, 2, 0, 1]
        expected_roots = [complex(1, 1), complex(1, -1), complex(-1, 1), complex(-1, -1)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertRootsEqual(expected_roots, roots)
    
    def test_quartic_quadruple_root(self):
        """测试四次多项式 - 四重根"""
        coefficients = [1, -4, 6, -4, 1]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(len(roots), 4)
        self.assertAllRootsCloseTo(complex(1), roots, tolerance=1e-6)
    
    def test_quintic_polynomial(self):
        """测试五次多项式 - 数值方法"""
        coefficients = [1, -15, 85, -225, 274, -120]
        expected_roots = [complex(1), complex(2), complex(3), complex(4), complex(5)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(len(roots), 5)
        for root in roots:
            self.assertTrue(
                any(abs(root - expected) < 1e-3 for expected in expected_roots),
                f"根 {root} 不在期望的根列表中"
            )
    
    def test_quintic_quintuple_root(self):
        """测试五次多项式 - 五重根 (1+x)^5 = x^5 + 5x^4 + 10x^3 + 10x^2 + 5x + 1"""
        coefficients = [1, 5, 10, 10, 5, 1]
        roots = PolynomialSolver.solve(coefficients)
        
        print(f"\n测试 (1+x)^5 的根:")
        for i, root in enumerate(roots, 1):
            print(f"  根 {i}: {root}")
            value = PolynomialSolver._evaluate_polynomial_complex([complex(c) for c in coefficients], root)
            print(f"       代入值: {value}")
        
        self.assertEqual(len(roots), 5)
        
        print("\n验证所有根都接近 -1:")
        for i, root in enumerate(roots, 1):
            distance = abs(root - complex(-1))
            print(f"  根 {i} 与 -1 的距离: {distance}")
        
        self.assertAllRootsCloseTo(complex(-1), roots, tolerance=1e-3)
    
    def test_sixth_degree_polynomial(self):
        """测试六次多项式 - 数值方法"""
        coefficients = [1, -21, 175, -735, 1624, -1764, 720]
        expected_roots = [complex(1), complex(2), complex(3), complex(4), complex(5), complex(6)]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(len(roots), 6)
        for root in roots:
            self.assertTrue(
                any(abs(root - expected) < 1e-3 for expected in expected_roots),
                f"根 {root} 不在期望的根列表中"
            )
    
    def test_sixth_degree_sixfold_root(self):
        """测试六次多项式 - 六重根 (1+x)^6"""
        coefficients = [1, 6, 15, 20, 15, 6, 1]
        roots = PolynomialSolver.solve(coefficients)
        
        print(f"\n测试 (1+x)^6 的根:")
        for i, root in enumerate(roots, 1):
            print(f"  根 {i}: {root}")
            value = PolynomialSolver._evaluate_polynomial_complex([complex(c) for c in coefficients], root)
            print(f"       代入值: {value}")
        
        self.assertEqual(len(roots), 6)
        
        print("\n验证所有根都接近 -1:")
        for i, root in enumerate(roots, 1):
            distance = abs(root - complex(-1))
            print(f"  根 {i} 与 -1 的距离: {distance}")
        
        self.assertAllRootsCloseTo(complex(-1), roots, tolerance=1e-3)
    
    def test_polynomial_with_zero_roots(self):
        """测试含有零根的多项式"""
        coefficients = [1, 0, -4, 0, 0]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(len(roots), 4)
        
        zero_count = sum(1 for root in roots if abs(root) < 1e-3)
        two_count = sum(1 for root in roots if abs(root - 2) < 1e-3)
        neg_two_count = sum(1 for root in roots if abs(root + 2) < 1e-3)
        
        self.assertTrue(zero_count >= 2, f"应该有至少2个零根，实际有 {zero_count} 个")
        self.assertTrue(two_count >= 1, f"应该有至少1个根为2，实际有 {two_count} 个")
        self.assertTrue(neg_two_count >= 1, f"应该有至少1个根为-2，实际有 {neg_two_count} 个")
    
    def test_polynomial_to_string(self):
        """测试多项式字符串转换"""
        coefficients = [1, -3, 2, 0, -5]
        poly_str = PolynomialSolver.polynomial_to_string(coefficients)
        self.assertIn("x^4", poly_str)
        self.assertIn("- 3x^3", poly_str)
        self.assertIn("+ 2x^2", poly_str)
        self.assertIn("- 5", poly_str)
    
    def test_format_root(self):
        """测试根格式化"""
        root1 = complex(2.5, 0)
        self.assertIn("2.5", PolynomialSolver.format_root(root1))
        
        root2 = complex(0, 3)
        self.assertIn("3i", PolynomialSolver.format_root(root2))
        
        root3 = complex(1, 2)
        formatted = PolynomialSolver.format_root(root3)
        self.assertIn("1", formatted)
        self.assertIn("2i", formatted)
    
    def test_normalize_coefficients(self):
        """测试系数规范化"""
        coefficients = [0, 0, 1, -3, 2]
        normalized = PolynomialSolver._normalize_coefficients(coefficients)
        self.assertEqual(normalized, [1, -3, 2])
    
    def test_degree_zero(self):
        """测试零次多项式"""
        coefficients = [5]
        roots = PolynomialSolver.solve(coefficients)
        self.assertEqual(roots, [])
    
    def test_degree_exceed_six(self):
        """测试超过6次的多项式"""
        coefficients = [1] + [0] * 6 + [-1]
        with self.assertRaises(ValueError):
            PolynomialSolver.solve(coefficients)


def run_tests():
    """运行测试"""
    print("=" * 60)
    print("多项式求解器测试（增强版）")
    print("=" * 60)
    print()
    
    loader = unittest.TestLoader()
    suite = loader.loadTestsFromTestCase(TestPolynomialSolver)
    
    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)
    
    print()
    print("=" * 60)
    if result.wasSuccessful():
        print("所有测试通过！")
    else:
        print(f"测试失败：{len(result.failures)} 个失败，{len(result.errors)} 个错误")
    print("=" * 60)
    
    return result.wasSuccessful()


if __name__ == "__main__":
    run_tests()
