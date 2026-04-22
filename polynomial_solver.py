import cmath
import math
from typing import List, Union, Tuple

Number = Union[int, float, complex]


class PolynomialSolver:
    """多项式求解器，支持1-6次多项式求根"""
    
    @staticmethod
    def solve(coefficients: List[float]) -> List[complex]:
        """
        求解多项式的根
        
        参数:
            coefficients: 多项式系数列表，从最高次到常数项
                          例如: [1, 0, -1] 表示 x² - 1
        
        返回:
            多项式的根列表（包含重根）
        """
        coefficients = PolynomialSolver._normalize_coefficients(coefficients)
        
        if len(coefficients) == 0:
            return []
        
        if len(coefficients) == 1:
            return []
        
        degree = len(coefficients) - 1
        
        if degree > 6:
            raise ValueError("本求解器仅支持不高于6次的多项式")
        
        if degree == 0:
            return []
        elif degree == 1:
            return PolynomialSolver._solve_linear(coefficients)
        elif degree == 2:
            return PolynomialSolver._solve_quadratic(coefficients)
        elif degree == 3:
            return PolynomialSolver._solve_cubic(coefficients)
        elif degree == 4:
            return PolynomialSolver._solve_quartic(coefficients)
        else:
            return PolynomialSolver._solve_numeric(coefficients)
    
    @staticmethod
    def _normalize_coefficients(coefficients: List[float]) -> List[float]:
        """规范化系数，去除前导零"""
        while len(coefficients) > 0 and abs(coefficients[0]) < 1e-12:
            coefficients = coefficients[1:]
        return coefficients
    
    @staticmethod
    def _solve_linear(coefficients: List[float]) -> List[complex]:
        """求解一次多项式 ax + b = 0"""
        a, b = coefficients
        if abs(a) < 1e-12:
            return []
        return [complex(-b / a)]
    
    @staticmethod
    def _solve_quadratic(coefficients: List[float]) -> List[complex]:
        """求解二次多项式 ax² + bx + c = 0"""
        a, b, c = coefficients
        if abs(a) < 1e-12:
            return PolynomialSolver._solve_linear([b, c])
        
        discriminant = b ** 2 - 4 * a * c
        sqrt_discriminant = cmath.sqrt(discriminant)
        
        if abs(b) > 1e10:
            if b > 0:
                root1 = (-b - sqrt_discriminant) / (2 * a)
                root2 = c / (a * root1) if abs(root1) > 1e-12 else complex(0)
            else:
                root1 = (-b + sqrt_discriminant) / (2 * a)
                root2 = c / (a * root1) if abs(root1) > 1e-12 else complex(0)
        else:
            root1 = (-b + sqrt_discriminant) / (2 * a)
            root2 = (-b - sqrt_discriminant) / (2 * a)
        
        return [root1, root2]
    
    @staticmethod
    def _solve_cubic(coefficients: List[float]) -> List[complex]:
        """
        求解三次多项式 ax³ + bx² + cx + d = 0
        使用卡尔达诺公式
        """
        a, b, c, d = coefficients
        if abs(a) < 1e-12:
            return PolynomialSolver._solve_quadratic([b, c, d])
        
        p = (3 * a * c - b ** 2) / (3 * a ** 2)
        q = (2 * b ** 3 - 9 * a * b * c + 27 * a ** 2 * d) / (27 * a ** 3)
        
        discriminant = (q / 2) ** 2 + (p / 3) ** 3
        
        if abs(discriminant) < 1e-12:
            if abs(p) < 1e-12:
                root = -b / (3 * a)
                return [root, root, root]
            else:
                root1 = (3 * q) / p - b / (3 * a)
                root2 = -(3 * q) / (2 * p) - b / (3 * a)
                return [root1, root2, root2]
        
        elif discriminant > 0:
            sqrt_discriminant = math.sqrt(discriminant)
            
            u_cube = -q / 2 + sqrt_discriminant
            v_cube = -q / 2 - sqrt_discriminant
            
            if abs(u_cube) < 1e-12:
                u = complex(0)
            elif u_cube > 0:
                u = u_cube ** (1/3)
            else:
                u = -(-u_cube) ** (1/3)
            
            if abs(v_cube) < 1e-12:
                v = complex(0)
            elif v_cube > 0:
                v = v_cube ** (1/3)
            else:
                v = -(-v_cube) ** (1/3)
            
            if abs(u * v + p / 3) > 1e-6:
                angle = cmath.phase(complex(u_cube))
                u = abs(u_cube) ** (1/3) * cmath.exp(1j * angle / 3)
                v = abs(v_cube) ** (1/3) * cmath.exp(1j * cmath.phase(complex(v_cube)) / 3)
            
            root1 = u + v - b / (3 * a)
            root2 = -(u + v) / 2 - b / (3 * a) + cmath.sqrt(3) * (u - v) / 2j
            root3 = -(u + v) / 2 - b / (3 * a) - cmath.sqrt(3) * (u - v) / 2j
            
            return [root1, root2, root3]
        
        else:
            r = math.sqrt((-p / 3) ** 3)
            theta = math.acos(-q / (2 * r))
            
            roots = []
            for k in range(3):
                angle = (theta + 2 * k * math.pi) / 3
                real_part = 2 * r ** (1/3) * math.cos(angle) - b / (3 * a)
                roots.append(complex(real_part))
            
            return roots
    
    @staticmethod
    def _solve_quartic(coefficients: List[float]) -> List[complex]:
        """
        求解四次多项式 ax⁴ + bx³ + cx² + dx + e = 0
        使用费拉里方法
        """
        a, b, c, d, e = coefficients
        if abs(a) < 1e-12:
            return PolynomialSolver._solve_cubic([b, c, d, e])
        
        p = (8 * a * c - 3 * b ** 2) / (8 * a ** 2)
        q = (b ** 3 - 4 * a * b * c + 8 * a ** 2 * d) / (8 * a ** 3)
        r = (-3 * b ** 4 + 16 * a * b ** 2 * c - 64 * a ** 2 * b * d + 256 * a ** 3 * e) / (256 * a ** 4)
        
        if abs(q) < 1e-10:
            quadratic_roots = PolynomialSolver._solve_quadratic([1, p, r])
            roots = []
            for root in quadratic_roots:
                sqrt_root = cmath.sqrt(root)
                roots.append(sqrt_root - b / (4 * a))
                roots.append(-sqrt_root - b / (4 * a))
            return roots
        
        resolvent_cubic = [1, -p, -4 * r, 4 * p * r - q ** 2]
        resolvent_roots = PolynomialSolver._solve_cubic(resolvent_cubic)
        
        y = None
        for root in resolvent_roots:
            if abs(root.imag) < 1e-10 and abs(root.real - p) > 1e-10:
                y = root.real
                break
        
        if y is None:
            for root in resolvent_roots:
                if abs(root.imag) < 1e-10:
                    y = root.real
                    break
        
        if y is None:
            y = resolvent_roots[0].real
        
        sqrt_term = cmath.sqrt(y - p)
        term1 = -(2 * q) / (2 * sqrt_term) if abs(sqrt_term) > 1e-10 else 0
        
        quad1_coeffs = [1, sqrt_term, (y + term1) / 2]
        quad2_coeffs = [1, -sqrt_term, (y - term1) / 2]
        
        roots1 = PolynomialSolver._solve_quadratic(quad1_coeffs)
        roots2 = PolynomialSolver._solve_quadratic(quad2_coeffs)
        
        return [r - b / (4 * a) for r in roots1 + roots2]
    
    @staticmethod
    def _solve_numeric(coefficients: List[float]) -> List[complex]:
        """
        数值方法求解高次多项式（5-6次）
        使用穆勒法（Muller's Method）结合多项式除法
        对重根更稳定
        """
        roots = []
        current_coeffs = [complex(c) for c in coefficients]
        original_coeffs = [complex(c) for c in coefficients]
        
        while len(current_coeffs) > 1:
            degree = len(current_coeffs) - 1
            
            if degree == 1:
                root = -current_coeffs[1] / current_coeffs[0]
                root = PolynomialSolver._polish_root(original_coeffs, root)
                roots.append(root)
                break
            
            root = PolynomialSolver._find_single_root_muller(current_coeffs)
            
            if root is None:
                root = PolynomialSolver._find_single_root_advanced(current_coeffs)
            
            if root is None:
                break
            
            root = PolynomialSolver._polish_root(original_coeffs, root)
            roots.append(root)
            
            current_coeffs = PolynomialSolver._polynomial_division_complex(current_coeffs, root)
            current_coeffs = PolynomialSolver._normalize_coefficients_complex(current_coeffs)
        
        if len(roots) < len(coefficients) - 1:
            remaining = len(coefficients) - 1 - len(roots)
            last_root = roots[-1] if roots else complex(0)
            for _ in range(remaining):
                roots.append(last_root)
        
        return roots
    
    @staticmethod
    def _normalize_coefficients_complex(coefficients: List[complex]) -> List[complex]:
        """规范化复系数，去除前导零"""
        while len(coefficients) > 0 and abs(coefficients[0]) < 1e-10:
            coefficients = coefficients[1:]
        return coefficients
    
    @staticmethod
    def _find_single_root_muller(coefficients: List[complex]) -> complex:
        """
        使用穆勒法（Muller's Method）找到多项式的一个根
        对重根和复根更稳定
        """
        degree = len(coefficients) - 1
        
        if degree == 0:
            return None
        if degree == 1:
            return -coefficients[1] / coefficients[0]
        
        initial_guesses_sets = [
            (complex(-1.1, 0), complex(-1, 0), complex(-0.9, 0)),
            (complex(-1, -0.1), complex(-1, 0), complex(-1, 0.1)),
            (complex(0, 0), complex(0.1, 0), complex(-0.1, 0)),
            (complex(1, 0), complex(1.1, 0), complex(0.9, 0)),
            (complex(0, 1), complex(0, 1.1), complex(0, 0.9)),
            (complex(-2, 0), complex(-1, 0), complex(0, 0)),
            (complex(0, 0), complex(1, 0), complex(2, 0)),
            (complex(-1, -1), complex(-1, 0), complex(-1, 1)),
        ]
        
        for guesses in initial_guesses_sets:
            root = PolynomialSolver._muller_method(coefficients, guesses[0], guesses[1], guesses[2])
            if root is not None:
                return root
        
        for i in range(50):
            angle = 2 * math.pi * i / 50
            r = 0.5 + (i // 10) * 0.5
            center = complex(r * math.cos(angle), r * math.sin(angle))
            guesses = (
                center * 0.9,
                center,
                center * 1.1
            )
            root = PolynomialSolver._muller_method(coefficients, guesses[0], guesses[1], guesses[2])
            if root is not None:
                return root
        
        return None
    
    @staticmethod
    def _muller_method(coefficients: List[complex], x0: complex, x1: complex, x2: complex,
                       max_iterations: int = 200, tolerance: float = 1e-12) -> complex:
        """
        穆勒法实现
        三个点构造二次插值，然后求根
        """
        for _ in range(max_iterations):
            f0 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x0)
            f1 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x1)
            f2 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x2)
            
            if abs(f2) < tolerance:
                return x2
            
            h0 = x1 - x0
            h1 = x2 - x1
            delta0 = (f1 - f0) / h0 if abs(h0) > 1e-15 else complex(0)
            delta1 = (f2 - f1) / h1 if abs(h1) > 1e-15 else complex(0)
            
            denominator = h0 + h1
            if abs(denominator) < 1e-15:
                a = complex(0)
            else:
                a = (delta1 - delta0) / denominator
            
            b = a * h1 + delta1
            c = f2
            
            discriminant = cmath.sqrt(b * b - 4 * a * c)
            
            if abs(b + discriminant) > abs(b - discriminant):
                denominator_muller = b + discriminant
            else:
                denominator_muller = b - discriminant
            
            if abs(denominator_muller) < 1e-15:
                dx = -c * 2 / (b + 1e-10)
            else:
                dx = -2 * c / denominator_muller
            
            x3 = x2 + dx
            
            if abs(x3 - x2) < tolerance * max(1, abs(x3)):
                f_final = PolynomialSolver._evaluate_polynomial_complex(coefficients, x3)
                if abs(f_final) < tolerance * 100:
                    return x3
            
            x0, x1, x2 = x1, x2, x3
        
        f_final = PolynomialSolver._evaluate_polynomial_complex(coefficients, x2)
        if abs(f_final) < 1e-6:
            return x2
        
        return None
    
    @staticmethod
    def _find_single_root_advanced(coefficients: List[complex]) -> complex:
        """
        高级根搜索方法，使用多种策略
        """
        degree = len(coefficients) - 1
        
        if degree <= 1:
            return None
        
        radius = PolynomialSolver._estimate_root_radius(coefficients)
        
        search_points = []
        
        n_search = 200
        for i in range(n_search):
            angle = 2 * math.pi * i / n_search
            for r_scale in [0.01, 0.1, 0.5, 1.0, 2.0, 5.0]:
                r = radius * r_scale
                search_points.append(complex(r * math.cos(angle), r * math.sin(angle)))
        
        search_points.extend([
            complex(-1, 0), complex(0, 0), complex(1, 0),
            complex(-2, 0), complex(2, 0), complex(-5, 0), complex(5, 0),
            complex(0, 1), complex(0, -1), complex(0, 2), complex(0, -2),
            complex(1, 1), complex(-1, -1), complex(1, -1), complex(-1, 1),
        ])
        
        best_root = None
        best_value = float('inf')
        
        for point in search_points:
            f_val = PolynomialSolver._evaluate_polynomial_complex(coefficients, point)
            f_abs = abs(f_val)
            
            if f_abs < best_value:
                best_value = f_abs
                best_root = point
            
            if f_abs < 1e-8:
                refined = PolynomialSolver._newton_raphson_complex(coefficients, point)
                if refined is not None:
                    return refined
        
        if best_root is not None:
            refined = PolynomialSolver._newton_raphson_complex(coefficients, best_root)
            if refined is not None:
                return refined
        
        return None
    
    @staticmethod
    def _estimate_root_radius(coefficients: List[complex]) -> float:
        """
        估计根的半径（使用柯西估计）
        """
        if len(coefficients) <= 1:
            return 1.0
        
        a_n = abs(coefficients[0])
        if a_n < 1e-15:
            return 1.0
        
        max_abs = 0.0
        for i in range(1, len(coefficients)):
            current_abs = abs(coefficients[i])
            if current_abs > max_abs:
                max_abs = current_abs
        
        return 1.0 + max_abs / a_n
    
    @staticmethod
    def _newton_raphson_complex(coefficients: List[complex], initial_guess: complex,
                                  max_iterations: int = 100, tolerance: float = 1e-10) -> complex:
        """
        复数版本的牛顿-拉夫逊迭代
        """
        x = initial_guess
        
        for i in range(max_iterations):
            f_x = PolynomialSolver._evaluate_polynomial_complex(coefficients, x)
            f_prime_x = PolynomialSolver._evaluate_derivative_complex(coefficients, x)
            
            if abs(f_x) < tolerance:
                return x
            
            if abs(f_prime_x) < 1e-12:
                f_prime_x = f_prime_x + 1e-12
            
            delta = f_x / f_prime_x
            
            step_size = 1.0
            for _ in range(10):
                x_new = x - step_size * delta
                f_new = PolynomialSolver._evaluate_polynomial_complex(coefficients, x_new)
                if abs(f_new) < abs(f_x):
                    break
                step_size *= 0.5
            else:
                x_new = x - delta
            
            if abs(x_new - x) < tolerance * max(1, abs(x_new)):
                f_final = PolynomialSolver._evaluate_polynomial_complex(coefficients, x_new)
                if abs(f_final) < tolerance * 10:
                    return x_new
            
            x = x_new
        
        f_final = PolynomialSolver._evaluate_polynomial_complex(coefficients, x)
        if abs(f_final) < 1e-6:
            return x
        
        return None
    
    @staticmethod
    def _polish_root(coefficients: List[complex], root: complex,
                      max_iterations: int = 50, tolerance: float = 1e-14) -> complex:
        """
        精化根，提高精度
        """
        x = root
        
        for _ in range(max_iterations):
            f_x = PolynomialSolver._evaluate_polynomial_complex(coefficients, x)
            f_prime_x = PolynomialSolver._evaluate_derivative_complex(coefficients, x)
            
            if abs(f_x) < tolerance:
                break
            
            if abs(f_prime_x) < 1e-12:
                break
            
            delta = f_x / f_prime_x
            x_new = x - delta
            
            if abs(x_new - x) < tolerance * max(1, abs(x_new)):
                x = x_new
                break
            
            x = x_new
        
        return x
    
    @staticmethod
    def _evaluate_polynomial_complex(coefficients: List[complex], x: complex) -> complex:
        """
        使用霍纳法则计算复系数多项式在x处的值
        """
        result = complex(0, 0)
        for coeff in coefficients:
            result = result * x + coeff
        return result
    
    @staticmethod
    def _evaluate_derivative_complex(coefficients: List[complex], x: complex) -> complex:
        """
        计算复系数多项式导数在x处的值
        """
        n = len(coefficients)
        if n <= 1:
            return complex(0, 0)
        
        result = complex(0, 0)
        degree = n - 1
        for i in range(n - 1):
            coeff = coefficients[i] * (degree - i)
            result = result * x + coeff
        return result
    
    @staticmethod
    def _polynomial_division_complex(coefficients: List[complex], root: complex) -> List[complex]:
        """
        复系数多项式除法：将多项式除以 (x - root)
        使用综合除法，保持完整精度
        """
        n = len(coefficients)
        if n <= 1:
            return []
        
        result = [complex(0, 0)] * (n - 1)
        result[0] = coefficients[0]
        
        for i in range(1, n - 1):
            result[i] = coefficients[i] + root * result[i - 1]
        
        return result
    
    @staticmethod
    def format_root(root: complex) -> str:
        """格式化根的显示"""
        if abs(root.imag) < 1e-6:
            return f"{root.real:.10f}"
        elif abs(root.real) < 1e-6:
            if root.imag > 0:
                return f"{root.imag:.10f}i"
            else:
                return f"{root.imag:.10f}i"
        else:
            if root.imag > 0:
                return f"{root.real:.10f} + {root.imag:.10f}i"
            else:
                return f"{root.real:.10f} - {abs(root.imag):.10f}i"

    @staticmethod
    def polynomial_to_string(coefficients: List[float]) -> str:
        """将系数转换为多项式字符串"""
        if not coefficients:
            return "0"
        
        terms = []
        degree = len(coefficients) - 1
        
        for i, coeff in enumerate(coefficients):
            if abs(coeff) < 1e-10:
                continue
            
            current_degree = degree - i
            abs_coeff = abs(coeff)
            
            if abs_coeff == 1 and current_degree > 0:
                coeff_str = ""
            else:
                coeff_str = f"{abs_coeff:.4g}"
            
            if current_degree == 0:
                term = coeff_str
            elif current_degree == 1:
                term = f"{coeff_str}x"
            else:
                term = f"{coeff_str}x^{current_degree}"
            
            if coeff > 0:
                terms.append(f"+ {term}")
            else:
                terms.append(f"- {term}")
        
        if not terms:
            return "0"
        
        result = " ".join(terms)
        if result.startswith("+ "):
            result = result[2:]
        elif result.startswith("- "):
            result = "-" + result[2:]
        
        return result


def main():
    """主函数 - 命令行界面"""
    print("=" * 60)
    print("多项式求根工具（增强版）")
    print("支持1-6次多项式求根，优化了重根处理")
    print("=" * 60)
    print()
    
    while True:
        try:
            degree = int(input("请输入多项式的次数（1-6，输入-1退出）: "))
            
            if degree == -1:
                print("\n感谢使用！")
                break
            
            if degree < 1 or degree > 6:
                print("错误：次数必须在1-6之间")
                print()
                continue
            
            print(f"\n请输入 {degree + 1} 个系数（从最高次到常数项）")
            print(f"例如：3次多项式 ax³ + bx² + cx + d 应输入 a b c d")
            print(f"提示：(1+x)^5 的展开式系数为：1 5 10 10 5 1")
            print()
            
            coefficients = []
            for i in range(degree + 1):
                current_degree = degree - i
                if current_degree == 0:
                    term_name = "常数项"
                elif current_degree == 1:
                    term_name = "x项"
                else:
                    term_name = f"x^{current_degree}项"
                
                coeff = float(input(f"请输入 {term_name} 的系数: "))
                coefficients.append(coeff)
            
            print()
            print("-" * 60)
            print(f"多项式: {PolynomialSolver.polynomial_to_string(coefficients)}")
            print("-" * 60)
            
            roots = PolynomialSolver.solve(coefficients)
            
            if not roots:
                print("未找到根")
            else:
                print(f"\n找到 {len(roots)} 个根:")
                for i, root in enumerate(roots, 1):
                    formatted_root = PolynomialSolver.format_root(root)
                    value_at_root = PolynomialSolver._evaluate_polynomial_complex(
                        [complex(c) for c in coefficients], root
                    )
                    print(f"  根 {i}: {formatted_root}")
                    if abs(value_at_root) > 1e-6:
                        print(f"         代入值: {value_at_root}")
            
            print()
            print("=" * 60)
            print()
            
        except ValueError as e:
            print(f"输入错误: {e}")
            print()
        except Exception as e:
            print(f"发生错误: {e}")
            print()


if __name__ == "__main__":
    main()
