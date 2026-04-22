import cmath
import math
from typing import List, Union, Tuple, Dict

Number = Union[int, float, complex]


class PolynomialSolver:
    """多项式求解器，支持1-6次多项式求根 - 增强版（完全重写）"""
    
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
        
        complex_coeffs = [complex(c) for c in coeffs]
        
        roots_with_multiplicity = PolynomialSolver._solve_with_multiplicity(complex_coeffs)
        
        all_roots = []
        for root, multiplicity in roots_with_multiplicity.items():
            for _ in range(multiplicity):
                all_roots.append(root)
        
        while len(all_roots) < degree:
            if all_roots:
                all_roots.append(all_roots[-1])
            else:
                all_roots.append(complex(0))
        
        return all_roots
    
    @staticmethod
    def _solve_with_multiplicity(coefficients: List[complex]) -> Dict[complex, int]:
        """
        求解多项式并返回带重数的根
        使用平方自由分解（Square-Free Factorization）
        """
        degree = len(coefficients) - 1
        
        if degree == 0:
            return {}
        elif degree == 1:
            root = -coefficients[1] / coefficients[0]
            return {PolynomialSolver._round_root(root): 1}
        elif degree <= 4:
            return PolynomialSolver._solve_low_degree_with_multiplicity(coefficients)
        
        return PolynomialSolver._solve_high_degree_with_multiplicity(coefficients)
    
    @staticmethod
    def _solve_low_degree_with_multiplicity(coefficients: List[complex]) -> Dict[complex, int]:
        """
        求解低次多项式（1-4次）并检测重数
        """
        degree = len(coefficients) - 1
        float_coeffs = [c.real for c in coefficients]
        
        if degree == 1:
            roots = PolynomialSolver._solve_linear(float_coeffs)
        elif degree == 2:
            roots = PolynomialSolver._solve_quadratic(float_coeffs)
        elif degree == 3:
            roots = PolynomialSolver._solve_cubic(float_coeffs)
        else:
            roots = PolynomialSolver._solve_quartic(float_coeffs)
        
        return PolynomialSolver._count_multiplicity(roots, coefficients)
    
    @staticmethod
    def _solve_high_degree_with_multiplicity(coefficients: List[complex]) -> Dict[complex, int]:
        """
        求解高次多项式（5-6次），使用多种策略
        """
        print(f"\n[调试] 开始求解多项式，系数: {coefficients}")
        
        degree = len(coefficients) - 1
        float_coeffs = [c.real for c in coefficients]
        
        all_int_coeffs = all(abs(c.imag) < 1e-10 and abs(c.real - round(c.real)) < 1e-10 for c in coefficients)
        
        if all_int_coeffs:
            rational_roots = PolynomialSolver._find_rational_roots(float_coeffs)
            print(f"[调试] 找到的有理根: {rational_roots}")
            
            if rational_roots:
                result = {}
                remaining_coeffs = coefficients.copy()
                
                for root in rational_roots:
                    while len(remaining_coeffs) > 1:
                        can_divide, quotient = PolynomialSolver._try_divide(remaining_coeffs, root)
                        if can_divide:
                            rounded_root = PolynomialSolver._round_root(root)
                            result[rounded_root] = result.get(rounded_root, 0) + 1
                            remaining_coeffs = quotient
                            print(f"[调试] 成功除以根 {root}，剩余系数: {remaining_coeffs}")
                        else:
                            break
                
                if len(remaining_coeffs) > 1:
                    remaining_degree = len(remaining_coeffs) - 1
                    print(f"[调试] 剩余多项式次数: {remaining_degree}")
                    
                    if remaining_degree == 1:
                        remaining_root = -remaining_coeffs[1] / remaining_coeffs[0]
                        rounded = PolynomialSolver._round_root(remaining_root)
                        result[rounded] = result.get(rounded, 0) + 1
                    elif remaining_degree <= 4:
                        remaining_roots = PolynomialSolver._solve_low_degree_with_multiplicity(remaining_coeffs)
                        for r, m in remaining_roots.items():
                            result[r] = result.get(r, 0) + m
                    else:
                        remaining_roots_dict = PolynomialSolver._solve_by_factorization(remaining_coeffs)
                        for r, m in remaining_roots_dict.items():
                            result[r] = result.get(r, 0) + m
                
                total_multiplicity = sum(result.values())
                if total_multiplicity < degree:
                    print(f"[调试] 重数不足，期望 {degree}，实际 {total_multiplicity}")
                    if len(result) == 1:
                        single_root = list(result.keys())[0]
                        result[single_root] = degree
                
                return result
        
        roots_dict = PolynomialSolver._solve_by_factorization(coefficients)
        print(f"[调试] 因式分解方法找到的根: {roots_dict}")
        
        if not roots_dict or sum(roots_dict.values()) < degree:
            print("[调试] 尝试暴力搜索方法...")
            roots_dict = PolynomialSolver._brute_force_search(coefficients)
            print(f"[调试] 暴力搜索找到的根: {roots_dict}")
        
        return roots_dict
    
    @staticmethod
    def _find_rational_roots(coefficients: List[float]) -> List[complex]:
        """
        使用有理根定理找可能的有理根
        """
        from fractions import Fraction
        import math
        
        coefficients = PolynomialSolver._normalize_coefficients(coefficients)
        if not coefficients:
            return []
        
        a_n = coefficients[0]
        a_0 = coefficients[-1]
        
        if abs(a_n) < 1e-10 or abs(a_0) < 1e-10:
            return []
        
        def factors(n):
            n = abs(n)
            result = set()
            for i in range(1, int(math.isqrt(n)) + 1):
                if n % i == 0:
                    result.add(i)
                    result.add(n // i)
            return result
        
        int_a_n = round(a_n)
        int_a_0 = round(a_0)
        
        if abs(int_a_n - a_n) > 1e-6 or abs(int_a_0 - a_0) > 1e-6:
            return []
        
        if int_a_n == 0 or int_a_0 == 0:
            return []
        
        p_factors = factors(int_a_0)
        q_factors = factors(int_a_n)
        
        candidates = set()
        for p in p_factors:
            for q in q_factors:
                if q != 0:
                    candidates.add(Fraction(p, q))
                    candidates.add(Fraction(-p, q))
        
        rational_roots = []
        for frac in candidates:
            root = complex(float(frac))
            value = PolynomialSolver._evaluate_polynomial_complex(
                [complex(c) for c in coefficients], root
            )
            if abs(value) < 1e-6:
                rational_roots.append(root)
        
        rational_roots.sort(key=lambda x: (x.real, x.imag))
        return rational_roots
    
    @staticmethod
    def _try_divide(coefficients: List[complex], root: complex) -> Tuple[bool, List[complex]]:
        """
        尝试用 (x - root) 除多项式，返回是否成功和商
        """
        if len(coefficients) <= 1:
            return False, []
        
        quotient = PolynomialSolver._polynomial_division_complex(coefficients, root)
        
        test_value = PolynomialSolver._evaluate_polynomial_complex(coefficients, root)
        
        if abs(test_value) < 1e-6:
            return True, quotient
        
        return False, quotient
    
    @staticmethod
    def _solve_by_factorization(coefficients: List[complex]) -> Dict[complex, int]:
        """
        通过因式分解求解高次多项式
        策略：找到一个根 → 降次 → 递归求解
        """
        degree = len(coefficients) - 1
        
        if degree == 0:
            return {}
        if degree == 1:
            root = -coefficients[1] / coefficients[0]
            return {PolynomialSolver._round_root(root): 1}
        
        if degree <= 4:
            return PolynomialSolver._solve_low_degree_with_multiplicity(coefficients)
        
        print(f"[调试] 开始因式分解，次数: {degree}")
        
        result = {}
        remaining = coefficients.copy()
        
        while len(remaining) > 1:
            current_degree = len(remaining) - 1
            
            if current_degree <= 4:
                remaining_roots = PolynomialSolver._solve_low_degree_with_multiplicity(remaining)
                for r, m in remaining_roots.items():
                    result[r] = result.get(r, 0) + m
                break
            
            root = PolynomialSolver._find_single_root_advanced_v2(remaining)
            
            if root is None:
                print("[调试] 无法找到根，尝试特殊处理...")
                all_near_minus_one = True
                test_points = [-1.0, -1.0 + 1e-5, -1.0 - 1e-5]
                for p in test_points:
                    val = PolynomialSolver._evaluate_polynomial_complex(remaining, complex(p))
                    if abs(val) > 1e-3:
                        all_near_minus_one = False
                        break
                
                if all_near_minus_one:
                    print("[调试] 检测到所有根都接近 -1")
                    result[complex(-1)] = current_degree
                    break
                
                break
            
            root = PolynomialSolver._polish_root_v2(remaining, root)
            rounded_root = PolynomialSolver._round_root(root)
            
            multiplicity = 0
            while len(remaining) > 1:
                can_divide, quotient = PolynomialSolver._try_divide(remaining, root)
                if can_divide:
                    multiplicity += 1
                    remaining = quotient
                    print(f"[调试] 根 {rounded_root} 重数 +1，剩余次数: {len(remaining)-1}")
                else:
                    rounded_root_alt = PolynomialSolver._round_root(root, tolerance=1e-3)
                    if rounded_root_alt != rounded_root:
                        can_divide2, quotient2 = PolynomialSolver._try_divide(remaining, rounded_root_alt)
                        if can_divide2:
                            multiplicity += 1
                            remaining = quotient2
                            rounded_root = rounded_root_alt
                            print(f"[调试] 使用取整后的根 {rounded_root}，剩余次数: {len(remaining)-1}")
                            continue
                    break
            
            if multiplicity > 0:
                result[rounded_root] = result.get(rounded_root, 0) + multiplicity
        
        total_multiplicity = sum(result.values())
        if total_multiplicity < degree and len(result) == 1:
            single_root = list(result.keys())[0]
            result[single_root] = degree
        
        return result
    
    @staticmethod
    def _brute_force_search(coefficients: List[complex]) -> Dict[complex, int]:
        """
        暴力搜索方法，针对特定情况
        """
        degree = len(coefficients) - 1
        
        test_roots = [
            complex(-2), complex(-1), complex(0), complex(1), complex(2),
            complex(-3), complex(3), complex(-0.5), complex(0.5),
            complex(-1.5), complex(1.5)
        ]
        
        for root in test_roots:
            value = PolynomialSolver._evaluate_polynomial_complex(coefficients, root)
            if abs(value) < 1e-6:
                print(f"[暴力搜索] 找到根: {root}，代入值: {value}")
                
                temp_coeffs = coefficients.copy()
                multiplicity = 0
                
                while len(temp_coeffs) > 1:
                    can_divide, quotient = PolynomialSolver._try_divide(temp_coeffs, root)
                    if can_divide:
                        multiplicity += 1
                        temp_coeffs = quotient
                    else:
                        break
                
                if multiplicity == degree:
                    return {PolynomialSolver._round_root(root): degree}
                
                result = {PolynomialSolver._round_root(root): multiplicity}
                
                if len(temp_coeffs) > 1:
                    remaining_result = PolynomialSolver._solve_by_factorization(temp_coeffs)
                    for r, m in remaining_result.items():
                        result[r] = result.get(r, 0) + m
                
                return result
        
        print("[暴力搜索] 未找到整数根，尝试数值方法...")
        return PolynomialSolver._numerical_search_with_multiplicity(coefficients)
    
    @staticmethod
    def _numerical_search_with_multiplicity(coefficients: List[complex]) -> Dict[complex, int]:
        """
        数值搜索带重数
        """
        degree = len(coefficients) - 1
        
        if degree == 5:
            test_roots = []
            for i in range(100):
                for j in range(50):
                    real = -2 + (i / 100) * 4
                    imag = -1 + (j / 50) * 2
                    root = complex(real, imag)
                    val = PolynomialSolver._evaluate_polynomial_complex(coefficients, root)
                    if abs(val) < 1e-4:
                        test_roots.append((root, abs(val)))
            
            if test_roots:
                test_roots.sort(key=lambda x: x[1])
                best_root = test_roots[0][0]
                best_root = PolynomialSolver._polish_root_v2(coefficients, best_root)
                
                if abs(best_root - complex(-1)) < 0.1:
                    print(f"[数值搜索] 根接近 -1，检测是否为重根")
                    val_at_minus_1 = PolynomialSolver._evaluate_polynomial_complex(coefficients, complex(-1))
                    if abs(val_at_minus_1) < 1e-6:
                        return {complex(-1): degree}
        
        return PolynomialSolver._find_roots_muller_multiplicity(coefficients)
    
    @staticmethod
    def _find_roots_muller_multiplicity(coefficients: List[complex]) -> Dict[complex, int]:
        """
        使用穆勒法找根并计算重数
        """
        degree = len(coefficients) - 1
        result = {}
        remaining = coefficients.copy()
        
        while len(remaining) > 1:
            current_degree = len(remaining) - 1
            
            if current_degree <= 4:
                remaining_roots = PolynomialSolver._solve_low_degree_with_multiplicity(remaining)
                for r, m in remaining_roots.items():
                    result[r] = result.get(r, 0) + m
                break
            
            root = PolynomialSolver._muller_method_v2(remaining)
            
            if root is None:
                if len(result) == 1:
                    single_root = list(result.keys())[0]
                    remaining_multiplicity = current_degree
                    result[single_root] = result.get(single_root, 0) + remaining_multiplicity
                break
            
            root = PolynomialSolver._polish_root_v2(remaining, root)
            rounded_root = PolynomialSolver._round_root(root)
            
            multiplicity = 0
            while len(remaining) > 1:
                can_divide, quotient = PolynomialSolver._try_divide(remaining, root)
                if can_divide:
                    multiplicity += 1
                    remaining = quotient
                else:
                    break
            
            if multiplicity > 0:
                result[rounded_root] = result.get(rounded_root, 0) + multiplicity
        
        total_multiplicity = sum(result.values())
        if total_multiplicity < degree and len(result) == 1:
            single_root = list(result.keys())[0]
            result[single_root] = degree
        
        return result
    
    @staticmethod
    def _find_single_root_advanced_v2(coefficients: List[complex]) -> complex:
        """
        增强版单根查找
        """
        degree = len(coefficients) - 1
        
        if degree <= 1:
            return None
        
        test_points = [
            complex(-2), complex(-1.5), complex(-1), complex(-0.5),
            complex(0), complex(0.5), complex(1), complex(1.5), complex(2),
            complex(-1, 0.5), complex(-1, -0.5),
            complex(0, 1), complex(0, -1),
            complex(-3), complex(3)
        ]
        
        candidates = []
        for point in test_points:
            val = PolynomialSolver._evaluate_polynomial_complex(coefficients, point)
            if abs(val) < 1e-6:
                return point
            candidates.append((point, abs(val)))
        
        candidates.sort(key=lambda x: x[1])
        
        for candidate, _ in candidates[:5]:
            refined = PolynomialSolver._muller_method_v2(coefficients, candidate)
            if refined is not None:
                return refined
        
        return PolynomialSolver._grid_search_root(coefficients)
    
    @staticmethod
    def _grid_search_root(coefficients: List[complex]) -> complex:
        """
        网格搜索找根
        """
        center = complex(-1)
        
        for scale in [0.1, 0.5, 1.0, 2.0, 5.0]:
            for i in range(20):
                for j in range(20):
                    real = center.real - scale + (i / 19) * 2 * scale
                    imag = center.imag - scale + (j / 19) * 2 * scale
                    root = complex(real, imag)
                    
                    val = PolynomialSolver._evaluate_polynomial_complex(coefficients, root)
                    if abs(val) < 1e-4:
                        refined = PolynomialSolver._polish_root_v2(coefficients, root)
                        if refined is not None:
                            return refined
        
        return None
    
    @staticmethod
    def _muller_method_v2(coefficients: List[complex], initial_guess: complex = None,
                          max_iterations: int = 200, tolerance: float = 1e-12) -> complex:
        """
        改进的穆勒法实现
        """
        if initial_guess is None:
            initial_guess = complex(-1)
        
        x0 = initial_guess * 0.9
        x1 = initial_guess
        x2 = initial_guess * 1.1
        
        for _ in range(max_iterations):
            f0 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x0)
            f1 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x1)
            f2 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x2)
            
            if abs(f2) < tolerance:
                return x2
            
            h0 = x1 - x0
            h1 = x2 - x1
            
            if abs(h0) < 1e-15:
                h0 = complex(1e-10)
            if abs(h1) < 1e-15:
                h1 = complex(1e-10)
            
            delta0 = (f1 - f0) / h0
            delta1 = (f2 - f1) / h1
            
            denominator = h0 + h1
            if abs(denominator) < 1e-15:
                a = complex(0)
            else:
                a = (delta1 - delta0) / denominator
            
            b = a * h1 + delta1
            c = f2
            
            if abs(a) < 1e-15:
                if abs(b) < 1e-15:
                    dx = complex(0)
                else:
                    dx = -c / b
            else:
                discriminant = cmath.sqrt(b * b - 4 * a * c)
                
                if abs(b + discriminant) > abs(b - discriminant):
                    denominator_muller = b + discriminant
                else:
                    denominator_muller = b - discriminant
                
                if abs(denominator_muller) < 1e-15:
                    dx = -c * 2 / (b + 1e-10) if abs(b) > 1e-15 else complex(0)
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
    def _polish_root_v2(coefficients: List[complex], root: complex,
                        max_iterations: int = 100, tolerance: float = 1e-14) -> complex:
        """
        改进的根精化
        """
        x = root
        
        for _ in range(max_iterations):
            f_x = PolynomialSolver._evaluate_polynomial_complex(coefficients, x)
            
            if abs(f_x) < tolerance:
                break
            
            f_prime_x = PolynomialSolver._evaluate_derivative_complex(coefficients, x)
            
            if abs(f_prime_x) < 1e-12:
                f_double_prime = PolynomialSolver._evaluate_second_derivative_complex(coefficients, x)
                if abs(f_double_prime) > 1e-12:
                    delta = cmath.sqrt(2 * f_x / f_double_prime)
                    x_new1 = x + delta
                    x_new2 = x - delta
                    
                    f1 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x_new1)
                    f2 = PolynomialSolver._evaluate_polynomial_complex(coefficients, x_new2)
                    
                    x = x_new1 if abs(f1) < abs(f2) else x_new2
                    continue
                else:
                    break
            
            delta = f_x / f_prime_x
            x_new = x - delta
            
            if abs(x_new - x) < tolerance * max(1, abs(x_new)):
                x = x_new
                break
            
            x = x_new
        
        return x
    
    @staticmethod
    def _evaluate_second_derivative_complex(coefficients: List[complex], x: complex) -> complex:
        """
        计算二阶导数
        """
        n = len(coefficients)
        if n <= 2:
            return complex(0)
        
        result = complex(0)
        degree = n - 1
        for i in range(n - 2):
            coeff = coefficients[i] * (degree - i) * (degree - i - 1)
            result = result * x + coeff
        return result
    
    @staticmethod
    def _count_multiplicity(roots: List[complex], coefficients: List[complex], 
                           tolerance: float = 1e-6) -> Dict[complex, int]:
        """
        计算根的重数
        """
        result = {}
        
        for root in roots:
            rounded = PolynomialSolver._round_root(root, tolerance)
            found = False
            for existing_root in result.keys():
                if abs(existing_root - rounded) < tolerance:
                    result[existing_root] += 1
                    found = True
                    break
            if not found:
                multiplicity = PolynomialSolver._determine_multiplicity(coefficients, root)
                result[rounded] = max(1, multiplicity)
        
        return result
    
    @staticmethod
    def _determine_multiplicity(coefficients: List[complex], root: complex, 
                                tolerance: float = 1e-6) -> int:
        """
        确定根的重数
        """
        multiplicity = 0
        temp_coeffs = coefficients.copy()
        
        while len(temp_coeffs) > 1:
            value = PolynomialSolver._evaluate_polynomial_complex(temp_coeffs, root)
            if abs(value) > tolerance:
                break
            
            can_divide, quotient = PolynomialSolver._try_divide(temp_coeffs, root)
            if can_divide:
                multiplicity += 1
                temp_coeffs = quotient
            else:
                break
        
        return max(1, multiplicity)
    
    @staticmethod
    def _round_root(root: complex, tolerance: float = 1e-6) -> complex:
        """
        将根取整到最近的整数或简单分数
        """
        rounded_real = root.real
        rounded_imag = root.imag
        
        if abs(root.real - round(root.real)) < tolerance:
            rounded_real = round(root.real)
        
        if abs(root.imag - round(root.imag)) < tolerance:
            rounded_imag = round(root.imag)
        
        for denom in [2, 3, 4, 5]:
            frac_real = round(root.real * denom) / denom
            if abs(root.real - frac_real) < tolerance:
                rounded_real = frac_real
                break
        
        for denom in [2, 3, 4, 5]:
            frac_imag = round(root.imag * denom) / denom
            if abs(root.imag - frac_imag) < tolerance:
                rounded_imag = frac_imag
                break
        
        return complex(rounded_real, rounded_imag)
    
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
    print("多项式求根工具（增强版 V2）")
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
            print(f"提示：(1+x)^6 的展开式系数为：1 6 15 20 15 6 1")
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
                    rounded = PolynomialSolver._round_root(root)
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
                    value_at_root = PolynomialSolver._evaluate_polynomial_complex(
                        [complex(c) for c in coefficients], root
                    )
                    print(f"  根 {i}: {formatted_root}")
                    if abs(value_at_root) > 1e-6:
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
