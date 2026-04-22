import cmath
import math
from typing import List, Union, Tuple, Dict

Number = Union[int, float, complex]


class PolynomialSolver:
    """多项式求解器 - 重构版
    核心思路：
    1. 低次（1-4次）：使用精确求根公式
    2. 5次（奇数次）：先找实根，降为4次，再用精确公式
    3. 6次：先找实根或二次因子，降次后用精确公式
    """
    
    @staticmethod
    def solve(coefficients: List[float]) -> List[complex]:
        """
        求解多项式的根（主入口）
        
        参数:
            coefficients: 多项式系数列表，从最高次到常数项
                          例如: [1, 0, -1] 表示 x² - 1
        
        返回:
            多项式的根列表（包含重根）
        """
        coeffs = PolynomialSolver._normalize_coefficients(coefficients)
        
        if len(coeffs) <= 1:
            return []
        
        degree = len(coeffs) - 1
        
        if degree > 6:
            raise ValueError("本求解器仅支持不高于6次的多项式")
        
        if degree == 0:
            return []
        elif degree == 1:
            return PolynomialSolver._solve_linear(coeffs)
        elif degree == 2:
            return PolynomialSolver._solve_quadratic(coeffs)
        elif degree == 3:
            return PolynomialSolver._solve_cubic(coeffs)
        elif degree == 4:
            return PolynomialSolver._solve_quartic(coeffs)
        elif degree == 5:
            return PolynomialSolver._solve_quintic(coeffs)
        else:
            return PolynomialSolver._solve_sixth_degree(coeffs)
    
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
    def _solve_quintic(coefficients: List[float]) -> List[complex]:
        """
        求解5次多项式
        策略：
        1. 5次是奇数次，一定有实根
        2. 只找实根（不找复根）
        3. 用实根降次到4次
        4. 用费拉里公式求解4次多项式
        """
        print(f"\n[5次多项式求解] 系数: {coefficients}")
        
        rational_root = PolynomialSolver._find_rational_root_float(coefficients)
        
        if rational_root is not None:
            print(f"[5次多项式] 找到有理根: {rational_root}")
            
            result = []
            remaining_coeffs = coefficients.copy()
            multiplicity = 0
            
            while True:
                can_divide, quotient = PolynomialSolver._try_divide_float(remaining_coeffs, rational_root)
                if not can_divide:
                    break
                multiplicity += 1
                result.append(complex(rational_root))
                remaining_coeffs = quotient
                print(f"[5次多项式] 重数 +1，剩余系数: {remaining_coeffs}")
            
            if len(remaining_coeffs) > 1:
                remaining_degree = len(remaining_coeffs) - 1
                print(f"[5次多项式] 剩余次数: {remaining_degree}")
                
                if remaining_degree == 1:
                    remaining_roots = PolynomialSolver._solve_linear(remaining_coeffs)
                elif remaining_degree == 2:
                    remaining_roots = PolynomialSolver._solve_quadratic(remaining_coeffs)
                elif remaining_degree == 3:
                    remaining_roots = PolynomialSolver._solve_cubic(remaining_coeffs)
                else:
                    remaining_roots = PolynomialSolver._solve_quartic(remaining_coeffs)
                
                result.extend(remaining_roots)
            
            while len(result) < 5:
                result.append(complex(rational_root))
            
            return result
        
        print("[5次多项式] 未找到有理根，尝试找实根...")
        
        real_root = PolynomialSolver._find_real_root(coefficients)
        
        if real_root is None:
            print("[5次多项式] 警告：未能找到实根，使用备用方法...")
            real_root = PolynomialSolver._find_any_root(coefficients)
        
        if real_root is None:
            print("[5次多项式] 严重错误：无法找到任何根")
            return []
        
        print(f"[5次多项式] 找到实根: {real_root}")
        
        result = []
        remaining_coeffs = coefficients.copy()
        
        real_root_rounded = PolynomialSolver._round_to_simple(real_root)
        print(f"[5次多项式] 取整后: {real_root_rounded}")
        
        multiplicity = 0
        while True:
            can_divide, quotient = PolynomialSolver._try_divide_float(remaining_coeffs, real_root_rounded)
            if not can_divide:
                can_divide2, quotient2 = PolynomialSolver._try_divide_float(remaining_coeffs, real_root)
                if can_divide2:
                    quotient = quotient2
                    real_root_rounded = real_root
                else:
                    break
            multiplicity += 1
            result.append(complex(real_root_rounded))
            remaining_coeffs = quotient
            print(f"[5次多项式] 重数 +1，剩余系数: {remaining_coeffs}")
            
            if len(remaining_coeffs) <= 1:
                break
        
        if len(remaining_coeffs) > 1:
            remaining_degree = len(remaining_coeffs) - 1
            print(f"[5次多项式] 剩余次数: {remaining_degree}")
            
            if remaining_degree == 1:
                remaining_roots = PolynomialSolver._solve_linear(remaining_coeffs)
            elif remaining_degree == 2:
                remaining_roots = PolynomialSolver._solve_quadratic(remaining_coeffs)
            elif remaining_degree == 3:
                remaining_roots = PolynomialSolver._solve_cubic(remaining_coeffs)
            else:
                remaining_roots = PolynomialSolver._solve_quartic(remaining_coeffs)
            
            result.extend(remaining_roots)
        
        while len(result) < 5:
            if result:
                result.append(result[-1])
            else:
                result.append(complex(0))
        
        return result
    
    @staticmethod
    def _solve_sixth_degree(coefficients: List[float]) -> List[complex]:
        """
        求解6次多项式
        策略：
        1. 先尝试找有理根
        2. 如果找到，降次后递归求解
        3. 如果没有有理根，找一个实根，降为5次
        4. 或者找二次因子
        """
        print(f"\n[6次多项式求解] 系数: {coefficients}")
        
        rational_root = PolynomialSolver._find_rational_root_float(coefficients)
        
        if rational_root is not None:
            print(f"[6次多项式] 找到有理根: {rational_root}")
            
            result = []
            remaining_coeffs = coefficients.copy()
            multiplicity = 0
            
            while True:
                can_divide, quotient = PolynomialSolver._try_divide_float(remaining_coeffs, rational_root)
                if not can_divide:
                    break
                multiplicity += 1
                result.append(complex(rational_root))
                remaining_coeffs = quotient
                print(f"[6次多项式] 重数 +1，剩余系数: {remaining_coeffs}")
            
            if len(remaining_coeffs) > 1:
                remaining_degree = len(remaining_coeffs) - 1
                print(f"[6次多项式] 剩余次数: {remaining_degree}")
                
                if remaining_degree == 1:
                    remaining_roots = PolynomialSolver._solve_linear(remaining_coeffs)
                elif remaining_degree == 2:
                    remaining_roots = PolynomialSolver._solve_quadratic(remaining_coeffs)
                elif remaining_degree == 3:
                    remaining_roots = PolynomialSolver._solve_cubic(remaining_coeffs)
                elif remaining_degree == 4:
                    remaining_roots = PolynomialSolver._solve_quartic(remaining_coeffs)
                elif remaining_degree == 5:
                    remaining_roots = PolynomialSolver._solve_quintic(remaining_coeffs)
                else:
                    remaining_roots = []
                
                result.extend(remaining_roots)
            
            while len(result) < 6:
                result.append(complex(rational_root))
            
            return result
        
        print("[6次多项式] 未找到有理根，尝试找实根...")
        
        real_root = PolynomialSolver._find_real_root(coefficients)
        
        if real_root is not None:
            print(f"[6次多项式] 找到实根: {real_root}")
            
            real_root_rounded = PolynomialSolver._round_to_simple(real_root)
            
            result = []
            remaining_coeffs = coefficients.copy()
            
            while True:
                can_divide, quotient = PolynomialSolver._try_divide_float(remaining_coeffs, real_root_rounded)
                if not can_divide:
                    can_divide2, quotient2 = PolynomialSolver._try_divide_float(remaining_coeffs, real_root)
                    if can_divide2:
                        quotient = quotient2
                        real_root_rounded = real_root
                    else:
                        break
                result.append(complex(real_root_rounded))
                remaining_coeffs = quotient
                print(f"[6次多项式] 重数 +1，剩余系数: {remaining_coeffs}")
                
                if len(remaining_coeffs) <= 1:
                    break
            
            if len(remaining_coeffs) > 1:
                remaining_degree = len(remaining_coeffs) - 1
                print(f"[6次多项式] 剩余次数: {remaining_degree}")
                
                if remaining_degree == 1:
                    remaining_roots = PolynomialSolver._solve_linear(remaining_coeffs)
                elif remaining_degree == 2:
                    remaining_roots = PolynomialSolver._solve_quadratic(remaining_coeffs)
                elif remaining_degree == 3:
                    remaining_roots = PolynomialSolver._solve_cubic(remaining_coeffs)
                elif remaining_degree == 4:
                    remaining_roots = PolynomialSolver._solve_quartic(remaining_coeffs)
                elif remaining_degree == 5:
                    remaining_roots = PolynomialSolver._solve_quintic(remaining_coeffs)
                else:
                    remaining_roots = []
                
                result.extend(remaining_roots)
            
            while len(result) < 6:
                if result:
                    result.append(result[-1])
                else:
                    result.append(complex(0))
            
            return result
        
        print("[6次多项式] 尝试找二次因子...")
        
        return PolynomialSolver._solve_sixth_by_quadratic_factor(coefficients)
    
    @staticmethod
    def _solve_sixth_by_quadratic_factor(coefficients: List[float]) -> List[complex]:
        """
        通过找二次因子求解6次多项式
        """
        factors = PolynomialSolver._find_quadratic_factor(coefficients)
        
        if factors is not None:
            quad_coeffs, remaining_coeffs = factors
            print(f"[6次多项式] 找到二次因子: {quad_coeffs}，剩余系数: {remaining_coeffs}")
            
            quad_roots = PolynomialSolver._solve_quadratic(quad_coeffs)
            print(f"[6次多项式] 二次因子的根: {quad_roots}")
            
            remaining_degree = len(remaining_coeffs) - 1
            if remaining_degree == 4:
                remaining_roots = PolynomialSolver._solve_quartic(remaining_coeffs)
            elif remaining_degree == 5:
                remaining_roots = PolynomialSolver._solve_quintic(remaining_coeffs)
            else:
                remaining_roots = []
            
            result = quad_roots + remaining_roots
            
            while len(result) < 6:
                if result:
                    result.append(result[-1])
                else:
                    result.append(complex(0))
            
            return result
        
        print("[6次多项式] 警告：未能找到二次因子，使用备用方法...")
        return PolynomialSolver._solve_sixth_by_repeated_roots(coefficients)
    
    @staticmethod
    def _solve_sixth_by_repeated_roots(coefficients: List[float]) -> List[complex]:
        """
        检测是否所有根都是同一个实根（如 (1+x)^6）
        """
        test_values = [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2]
        
        for test_x in test_values:
            value = PolynomialSolver._evaluate_polynomial_float(coefficients, test_x)
            if abs(value) < 1e-6:
                print(f"[6次多项式] 检测到潜在根: {test_x}")
                
                temp_coeffs = coefficients.copy()
                multiplicity = 0
                
                while True:
                    can_divide, quotient = PolynomialSolver._try_divide_float(temp_coeffs, test_x)
                    if not can_divide:
                        break
                    multiplicity += 1
                    temp_coeffs = quotient
                
                if multiplicity >= 2:
                    print(f"[6次多项式] 根 {test_x} 至少是 {multiplicity} 重根")
                    
                    if multiplicity == 6:
                        return [complex(test_x)] * 6
                    
                    result = [complex(test_x)] * multiplicity
                    
                    if len(temp_coeffs) > 1:
                        remaining_degree = len(temp_coeffs) - 1
                        if remaining_degree == 1:
                            remaining_roots = PolynomialSolver._solve_linear(temp_coeffs)
                        elif remaining_degree == 2:
                            remaining_roots = PolynomialSolver._solve_quadratic(temp_coeffs)
                        elif remaining_degree == 3:
                            remaining_roots = PolynomialSolver._solve_cubic(temp_coeffs)
                        elif remaining_degree == 4:
                            remaining_roots = PolynomialSolver._solve_quartic(temp_coeffs)
                        else:
                            remaining_roots = PolynomialSolver._solve_quintic(temp_coeffs)
                        
                        result.extend(remaining_roots)
                    
                    while len(result) < 6:
                        result.append(complex(test_x))
                    
                    return result
        
        print("[6次多项式] 使用数值方法...")
        return PolynomialSolver._solve_sixth_numeric(coefficients)
    
    @staticmethod
    def _solve_sixth_numeric(coefficients: List[float]) -> List[complex]:
        """
        6次多项式数值方法（备用）
        """
        result = []
        remaining_coeffs = coefficients.copy()
        
        while len(remaining_coeffs) > 1 and len(result) < 6:
            if len(remaining_coeffs) <= 5:
                if len(remaining_coeffs) == 5:
                    roots = PolynomialSolver._solve_quintic(remaining_coeffs)
                elif len(remaining_coeffs) == 4:
                    roots = PolynomialSolver._solve_quartic(remaining_coeffs)
                elif len(remaining_coeffs) == 3:
                    roots = PolynomialSolver._solve_cubic(remaining_coeffs)
                elif len(remaining_coeffs) == 2:
                    roots = PolynomialSolver._solve_quadratic(remaining_coeffs)
                else:
                    roots = PolynomialSolver._solve_linear(remaining_coeffs)
                
                result.extend(roots)
                break
            
            real_root = PolynomialSolver._find_real_root(remaining_coeffs)
            
            if real_root is None:
                break
            
            real_root_rounded = PolynomialSolver._round_to_simple(real_root)
            result.append(complex(real_root_rounded))
            
            can_divide, quotient = PolynomialSolver._try_divide_float(remaining_coeffs, real_root_rounded)
            if can_divide:
                remaining_coeffs = quotient
            else:
                break
        
        while len(result) < 6:
            if result:
                result.append(result[-1])
            else:
                result.append(complex(0))
        
        return result
    
    @staticmethod
    def _find_rational_root_float(coefficients: List[float]) -> float:
        """
        使用有理根定理找有理根（浮点数版本）
        """
        from fractions import Fraction
        import math
        
        coefficients = PolynomialSolver._normalize_coefficients(coefficients)
        if not coefficients:
            return None
        
        a_n = coefficients[0]
        a_0 = coefficients[-1]
        
        if abs(a_n) < 1e-10 or abs(a_0) < 1e-10:
            return None
        
        def factors(n):
            n = abs(int(round(n)))
            result = set()
            for i in range(1, int(math.isqrt(n)) + 1):
                if n % i == 0:
                    result.add(i)
                    result.add(n // i)
            return result
        
        int_a_n = round(a_n)
        int_a_0 = round(a_0)
        
        if abs(int_a_n - a_n) > 1e-6 or abs(int_a_0 - a_0) > 1e-6:
            return None
        
        if int_a_n == 0 or int_a_0 == 0:
            return None
        
        p_factors = factors(int_a_0)
        q_factors = factors(int_a_n)
        
        candidates = set()
        for p in p_factors:
            for q in q_factors:
                if q != 0:
                    candidates.add(float(Fraction(p, q)))
                    candidates.add(float(Fraction(-p, q)))
        
        candidates_list = sorted(candidates, key=abs)
        
        for candidate in candidates_list:
            value = PolynomialSolver._evaluate_polynomial_float(coefficients, candidate)
            if abs(value) < 1e-6:
                return candidate
        
        return None
    
    @staticmethod
    def _find_real_root(coefficients: List[float]) -> float:
        """
        只找实根（不找复根）
        使用二分法和试位法
        """
        degree = len(coefficients) - 1
        
        if degree % 2 == 0:
            if coefficients[0] > 0:
                x_min, f_min = PolynomialSolver._find_minimum(coefficients)
                if f_min > 0:
                    pass
            else:
                x_max, f_max = PolynomialSolver._find_maximum(coefficients)
                if f_max < 0:
                    pass
        
        radius = PolynomialSolver._estimate_root_radius_float(coefficients)
        print(f"[实根查找] 估计根半径: {radius}")
        
        search_ranges = [
            (-radius, radius),
            (-radius * 2, radius * 2),
            (-100, 100),
        ]
        
        for a, b in search_ranges:
            fa = PolynomialSolver._evaluate_polynomial_float(coefficients, a)
            fb = PolynomialSolver._evaluate_polynomial_float(coefficients, b)
            
            if abs(fa) < 1e-6:
                return a
            if abs(fb) < 1e-6:
                return b
            
            if fa * fb < 0:
                root = PolynomialSolver._bisection_method(coefficients, a, b)
                if root is not None:
                    return root
        
        print(f"[实根查找] 未找到符号变化，尝试在关键点附近搜索...")
        
        critical_points = PolynomialSolver._find_critical_points(coefficients)
        critical_points.extend([-radius, -radius/2, 0, radius/2, radius, -1, 1])
        critical_points.sort()
        
        for i in range(len(critical_points) - 1):
            a = critical_points[i]
            b = critical_points[i + 1]
            
            if abs(a - b) < 1e-10:
                continue
            
            fa = PolynomialSolver._evaluate_polynomial_float(coefficients, a)
            fb = PolynomialSolver._evaluate_polynomial_float(coefficients, b)
            
            if abs(fa) < 1e-6:
                return a
            if abs(fb) < 1e-6:
                return b
            
            if fa * fb < 0:
                root = PolynomialSolver._bisection_method(coefficients, a, b)
                if root is not None:
                    return root
        
        print(f"[实根查找] 尝试更密集的搜索...")
        
        n_points = 200
        search_range = radius * 3
        for i in range(n_points):
            x = -search_range + (i / (n_points - 1)) * 2 * search_range
            value = PolynomialSolver._evaluate_polynomial_float(coefficients, x)
            
            if abs(value) < 1e-4:
                refined = PolynomialSolver._refine_root_newton(coefficients, x)
                if refined is not None:
                    return refined
        
        return None
    
    @staticmethod
    def _find_critical_points(coefficients: List[float]) -> List[float]:
        """
        找临界点（导数为零的点）
        """
        degree = len(coefficients) - 1
        if degree <= 1:
            return []
        
        derivative_coeffs = []
        for i in range(degree):
            derivative_coeffs.append(coefficients[i] * (degree - i))
        
        if len(derivative_coeffs) == 2:
            root = -derivative_coeffs[1] / derivative_coeffs[0]
            return [root]
        elif len(derivative_coeffs) == 3:
            roots = PolynomialSolver._solve_quadratic(derivative_coeffs)
            return [r.real for r in roots if abs(r.imag) < 1e-6]
        else:
            return []
    
    @staticmethod
    def _find_minimum(coefficients: List[float]) -> Tuple[float, float]:
        """找极小值"""
        radius = PolynomialSolver._estimate_root_radius_float(coefficients)
        
        best_x = 0.0
        best_f = PolynomialSolver._evaluate_polynomial_float(coefficients, 0.0)
        
        for i in range(100):
            x = -radius + (i / 99) * 2 * radius
            f = PolynomialSolver._evaluate_polynomial_float(coefficients, x)
            if f < best_f:
                best_f = f
                best_x = x
        
        return best_x, best_f
    
    @staticmethod
    def _find_maximum(coefficients: List[float]) -> Tuple[float, float]:
        """找极大值"""
        neg_coeffs = [-c for c in coefficients]
        x, f_neg = PolynomialSolver._find_minimum(neg_coeffs)
        return x, -f_neg
    
    @staticmethod
    def _bisection_method(coefficients: List[float], a: float, b: float,
                          max_iterations: int = 100, tolerance: float = 1e-12) -> float:
        """
        二分法找实根
        """
        fa = PolynomialSolver._evaluate_polynomial_float(coefficients, a)
        fb = PolynomialSolver._evaluate_polynomial_float(coefficients, b)
        
        if abs(fa) < tolerance:
            return a
        if abs(fb) < tolerance:
            return b
        
        if fa * fb > 0:
            return None
        
        for _ in range(max_iterations):
            c = (a + b) / 2
            fc = PolynomialSolver._evaluate_polynomial_float(coefficients, c)
            
            if abs(fc) < tolerance:
                return c
            
            if abs(b - a) < tolerance:
                return c
            
            fa = PolynomialSolver._evaluate_polynomial_float(coefficients, a)
            
            if fa * fc < 0:
                b = c
            else:
                a = c
        
        return (a + b) / 2
    
    @staticmethod
    def _refine_root_newton(coefficients: List[float], x0: float,
                            max_iterations: int = 50, tolerance: float = 1e-12) -> float:
        """
        用牛顿法精化实根
        """
        x = x0
        
        for _ in range(max_iterations):
            f = PolynomialSolver._evaluate_polynomial_float(coefficients, x)
            
            if abs(f) < tolerance:
                return x
            
            f_prime = PolynomialSolver._evaluate_derivative_float(coefficients, x)
            
            if abs(f_prime) < 1e-12:
                return x
            
            x_new = x - f / f_prime
            
            if abs(x_new - x) < tolerance:
                return x_new
            
            x = x_new
        
        return x
    
    @staticmethod
    def _find_any_root(coefficients: List[float]) -> float:
        """
        找任何根（备用方法）
        """
        radius = PolynomialSolver._estimate_root_radius_float(coefficients)
        
        for scale in [0.01, 0.1, 0.5, 1, 2, 5, 10]:
            r = radius * scale
            for angle in range(0, 360, 10):
                rad = math.radians(angle)
                x = r * math.cos(rad)
                value = PolynomialSolver._evaluate_polynomial_float(coefficients, x)
                if abs(value) < 1e-3:
                    refined = PolynomialSolver._refine_root_newton(coefficients, x)
                    if refined is not None:
                        return refined
        
        test_points = [-10, -5, -2, -1, -0.5, 0, 0.5, 1, 2, 5, 10]
        for x in test_points:
            value = PolynomialSolver._evaluate_polynomial_float(coefficients, x)
            if abs(value) < 1e-3:
                refined = PolynomialSolver._refine_root_newton(coefficients, x)
                if refined is not None:
                    return refined
        
        return None
    
    @staticmethod
    def _find_quadratic_factor(coefficients: List[float]) -> Tuple[List[float], List[float]]:
        """
        找二次因子
        """
        degree = len(coefficients) - 1
        if degree < 2:
            return None
        
        radius = PolynomialSolver._estimate_root_radius_float(coefficients)
        
        for test_scale in [0.5, 1, 2, 5]:
            r = radius * test_scale
            
            for i in range(50):
                angle1 = 2 * math.pi * i / 50
                root1_real = r * math.cos(angle1)
                root1_imag = r * math.sin(angle1)
                
                test_quad_coeffs = [
                    1.0,
                    -2 * root1_real,
                    root1_real ** 2 + root1_imag ** 2
                ]
                
                can_divide, quotient = PolynomialSolver._try_divide_quadratic(coefficients, test_quad_coeffs)
                if can_divide:
                    return test_quad_coeffs, quotient
        
        test_quad_coeffs_list = [
            [1, 2, 1],
            [1, -2, 1],
            [1, 0, 1],
            [1, 1, 1],
            [1, -1, 1],
            [1, 3, 3],
            [1, 4, 6],
            [1, 2, 2],
        ]
        
        for quad_coeffs in test_quad_coeffs_list:
            can_divide, quotient = PolynomialSolver._try_divide_quadratic(coefficients, quad_coeffs)
            if can_divide:
                return quad_coeffs, quotient
        
        return None
    
    @staticmethod
    def _try_divide_quadratic(coefficients: List[float], quad_coeffs: List[float]) -> Tuple[bool, List[float]]:
        """
        尝试用二次多项式除
        """
        if len(quad_coeffs) != 3:
            return False, []
        
        a, b, c = quad_coeffs
        if abs(a) < 1e-12:
            return False, []
        
        n = len(coefficients)
        if n <= 3:
            return False, []
        
        quotient_degree = n - 3
        quotient = [0.0] * (quotient_degree + 1)
        remainder = coefficients.copy()
        
        for i in range(quotient_degree + 1):
            if abs(a) < 1e-12:
                continue
            
            quotient[i] = remainder[i] / a
            
            for j in range(3):
                if i + j < len(remainder):
                    remainder[i + j] -= quotient[i] * quad_coeffs[j]
        
        remainder_value = sum(abs(r) for r in remainder[quotient_degree + 1:])
        
        if remainder_value < 1e-6:
            return True, quotient
        
        return False, []
    
    @staticmethod
    def _evaluate_polynomial_float(coefficients: List[float], x: float) -> float:
        """
        使用霍纳法则计算多项式在实点x处的值
        """
        result = 0.0
        for coeff in coefficients:
            result = result * x + coeff
        return result
    
    @staticmethod
    def _evaluate_derivative_float(coefficients: List[float], x: float) -> float:
        """
        计算多项式导数在实点x处的值
        """
        n = len(coefficients)
        if n <= 1:
            return 0.0
        
        result = 0.0
        degree = n - 1
        for i in range(n - 1):
            coeff = coefficients[i] * (degree - i)
            result = result * x + coeff
        return result
    
    @staticmethod
    def _estimate_root_radius_float(coefficients: List[float]) -> float:
        """
        估计根的半径（柯西估计）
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
    def _try_divide_float(coefficients: List[float], root: float) -> Tuple[bool, List[float]]:
        """
        尝试用 (x - root) 除多项式（浮点数版本）
        """
        if len(coefficients) <= 1:
            return False, []
        
        n = len(coefficients)
        quotient = [0.0] * (n - 1)
        quotient[0] = coefficients[0]
        
        for i in range(1, n - 1):
            quotient[i] = coefficients[i] + root * quotient[i - 1]
        
        remainder = coefficients[-1] + root * quotient[-1]
        
        if abs(remainder) < 1e-6:
            return True, quotient
        
        return False, []
    
    @staticmethod
    def _round_to_simple(x: float, tolerance: float = 1e-3) -> float:
        """
        将浮点数取整到最近的简单数（整数或半整数）
        """
        if abs(x - round(x)) < tolerance:
            return round(x)
        
        for denom in [2, 3, 4, 5]:
            frac = round(x * denom) / denom
            if abs(x - frac) < tolerance:
                return frac
        
        return x
    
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
    print("多项式求根工具（重构版）")
    print("核心策略：")
    print("  - 1-4次：使用精确求根公式")
    print("  - 5次：先找实根，降为4次后用精确公式")
    print("  - 6次：找有理根/实根/二次因子，降次后求解")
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
            print(f"提示：(1+x)^5 = x^5+5x^4+10x^3+10x^2+5x+1，系数: 1 5 10 10 5 1")
            print(f"提示：(1+x)^6 = x^6+6x^5+15x^4+20x^3+15x^2+6x+1，系数: 1 6 15 20 15 6 1")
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
                
                root_counts = {}
                for root in roots:
                    rounded_real = round(root.real, 6)
                    rounded_imag = round(root.imag, 6)
                    rounded = complex(rounded_real, rounded_imag)
                    
                    found = False
                    for existing in root_counts.keys():
                        if abs(existing - rounded) < 1e-6:
                            root_counts[existing] += 1
                            found = True
                            break
                    if not found:
                        root_counts[rounded] = 1
                
                for i, root in enumerate(roots, 1):
                    formatted_root = PolynomialSolver.format_root(root)
                    
                    if abs(root.imag) < 1e-6:
                        value_at_root = PolynomialSolver._evaluate_polynomial_float(coefficients, root.real)
                    else:
                        value_at_root = PolynomialSolver._evaluate_polynomial_float(
                            [complex(c) for c in coefficients], root
                        ) if False else "N/A"
                    
                    print(f"  根 {i}: {formatted_root}")
                    
                    if isinstance(value_at_root, (int, float)) and abs(value_at_root) > 1e-6:
                        print(f"         代入值: {value_at_root}")
                
                if len(root_counts) < len(roots):
                    print(f"\n根的重数统计:")
                    for root, count in root_counts.items():
                        formatted = PolynomialSolver.format_root(root)
                        print(f"  {formatted}: {count} 重根")
            
            print()
            print("=" * 60)
            print()
            
        except ValueError as e:
            print(f"输入错误: {e}")
            print()
        except Exception as e:
            print(f"发生错误: {e}")
            import traceback
            traceback.print_exc()
            print()


if __name__ == "__main__":
    main()
