import cmath
import math
from typing import List, Union, Tuple

Number = Union[int, float, complex]


def _complex_cbrt(z: complex) -> complex:
    """
    计算复数的主立方根
    使用极坐标形式计算，确保数值稳定性
    """
    if abs(z) < 1e-20:
        return complex(0, 0)
    
    r = abs(z)
    theta = cmath.phase(z)
    
    r_cbrt = r ** (1/3)
    theta_cbrt = theta / 3
    
    return r_cbrt * complex(math.cos(theta_cbrt), math.sin(theta_cbrt))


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
        while len(coefficients) > 0 and abs(coefficients[0]) < 1e-10:
            coefficients = coefficients[1:]
        return coefficients
    
    @staticmethod
    def _solve_linear(coefficients: List[float]) -> List[complex]:
        """求解一次多项式 ax + b = 0"""
        a, b = coefficients
        if abs(a) < 1e-10:
            return []
        return [complex(-b / a)]
    
    @staticmethod
    def _solve_quadratic(coefficients: List[float]) -> List[complex]:
        """求解二次多项式 ax² + bx + c = 0"""
        a, b, c = coefficients
        if abs(a) < 1e-10:
            return PolynomialSolver._solve_linear([b, c])
        
        discriminant = b ** 2 - 4 * a * c
        sqrt_discriminant = cmath.sqrt(discriminant)
        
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
        if abs(a) < 1e-10:
            return PolynomialSolver._solve_quadratic([b, c, d])
        
        p = (3 * a * c - b ** 2) / (3 * a ** 2)
        q = (2 * b ** 3 - 9 * a * b * c + 27 * a ** 2 * d) / (27 * a ** 3)
        
        discriminant = (q / 2) ** 2 + (p / 3) ** 3
        
        if abs(discriminant) < 1e-10:
            if abs(p) < 1e-10:
                root = -b / (3 * a)
                return [root, root, root]
            else:
                root1 = (3 * q) / p - b / (3 * a)
                root2 = -(3 * q) / (2 * p) - b / (3 * a)
                return [root1, root2, root2]
        
        elif discriminant > 0:
            sqrt_discriminant = math.sqrt(discriminant)
            u_term = complex(-q / 2 + sqrt_discriminant)
            v_term = complex(-q / 2 - sqrt_discriminant)
            u = _complex_cbrt(u_term)
            v = _complex_cbrt(v_term)
            
            if abs(u * v + p / 3) > 1e-10:
                v = (-p / 3) / u
            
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
        if abs(a) < 1e-10:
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
        使用牛顿-拉夫逊方法结合多项式除法
        """
        roots = []
        current_coeffs = coefficients.copy()
        
        while len(current_coeffs) > 1:
            root = PolynomialSolver._find_single_root(current_coeffs)
            if root is None:
                break
            
            roots.append(root)
            current_coeffs = PolynomialSolver._polynomial_division(current_coeffs, root)
            current_coeffs = PolynomialSolver._normalize_coefficients(current_coeffs)
        
        return roots
    
    @staticmethod
    def _find_single_root(coefficients: List[float]) -> complex:
        """
        使用牛顿-拉夫逊方法找到多项式的一个根
        """
        degree = len(coefficients) - 1
        
        if degree == 0:
            return None
        if degree == 1:
            return complex(-coefficients[1] / coefficients[0])
        
        initial_guesses = [
            complex(0, 0),
            complex(1, 0),
            complex(-1, 0),
            complex(0, 1),
            complex(0, -1),
            complex(1, 1),
            complex(-1, -1),
            complex(10, 0),
            complex(-10, 0),
        ]
        
        for guess in initial_guesses:
            root = PolynomialSolver._newton_raphson(coefficients, guess)
            if root is not None:
                return root
        
        for i in range(100):
            angle = 2 * math.pi * i / 100
            guess = complex(math.cos(angle), math.sin(angle)) * (i // 20 + 1)
            root = PolynomialSolver._newton_raphson(coefficients, guess)
            if root is not None:
                return root
        
        return None
    
    @staticmethod
    def _newton_raphson(coefficients: List[float], initial_guess: complex, 
                        max_iterations: int = 1000, tolerance: float = 1e-10) -> complex:
        """
        牛顿-拉夫逊迭代法求解根
        改进数值稳定性：当导数接近零时停止迭代，避免除零错误
        """
        x = initial_guess
        best_x = x
        best_f = abs(PolynomialSolver._evaluate_polynomial(coefficients, x))
        
        for _ in range(max_iterations):
            f_x = PolynomialSolver._evaluate_polynomial(coefficients, x)
            f_prime_x = PolynomialSolver._evaluate_derivative(coefficients, x)
            
            current_f = abs(f_x)
            if current_f < best_f:
                best_f = current_f
                best_x = x
            
            if abs(f_prime_x) < 1e-12:
                break
            
            delta = f_x / f_prime_x
            
            step_size = abs(delta)
            if step_size > 1e10:
                break
            
            x_new = x - delta
            
            if abs(x_new - x) < tolerance:
                f_final = PolynomialSolver._evaluate_polynomial(coefficients, x_new)
                if abs(f_final) < tolerance * 10:
                    return x_new
            
            x = x_new
        
        f_final = PolynomialSolver._evaluate_polynomial(coefficients, best_x)
        if abs(f_final) < tolerance * 100:
            return best_x
        
        return None
    
    @staticmethod
    def _evaluate_polynomial(coefficients: List[float], x: complex) -> complex:
        """
        使用霍纳法则计算多项式在x处的值
        """
        result = complex(0, 0)
        for coeff in coefficients:
            result = result * x + coeff
        return result
    
    @staticmethod
    def _evaluate_derivative(coefficients: List[float], x: complex) -> complex:
        """
        计算多项式导数在x处的值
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
    def _polynomial_division(coefficients: List[float], root: complex) -> List[complex]:
        """
        多项式除法：将多项式除以 (x - root)
        使用综合除法，返回复数系数列表以保持精度
        """
        n = len(coefficients)
        if n <= 1:
            return []
        
        result = [complex(0, 0)] * (n - 1)
        result[0] = complex(coefficients[0])
        
        for i in range(1, n - 1):
            result[i] = complex(coefficients[i]) + root * result[i - 1]
        
        remainder = complex(coefficients[-1]) + root * result[-1]
        
        if abs(remainder) > 1e-6:
            pass
        
        return result

    @staticmethod
    def format_root(root: complex) -> str:
        """格式化根的显示"""
        if abs(root.imag) < 1e-6:
            return f"{root.real:.6f}"
        elif abs(root.real) < 1e-6:
            return f"{root.imag:.6f}i"
        else:
            if root.imag > 0:
                return f"{root.real:.6f} + {root.imag:.6f}i"
            else:
                return f"{root.real:.6f} - {abs(root.imag):.6f}i"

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
    print("多项式求根工具")
    print("支持1-6次多项式求根")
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
                    value_at_root = PolynomialSolver._evaluate_polynomial(coefficients, root)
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
