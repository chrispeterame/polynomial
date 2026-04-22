import os
import sys

print('=' * 60)
print('  多项式求根工具 - Web服务启动器')
print('=' * 60)
print()

print('[步骤 1/4] 检查依赖...')
print()

missing_deps = []

try:
    from flask import Flask, render_template, request, jsonify, send_from_directory
    print('[OK] flask 已安装')
except ImportError:
    print('[错误] flask 未安装')
    missing_deps.append('flask')

try:
    from flask_cors import CORS
    print('[OK] flask-cors 已安装')
except ImportError:
    print('[警告] flask-cors 未安装（跨域功能可能受限）')
    missing_deps.append('flask-cors')

try:
    from polynomial_solver import PolynomialSolver
    print('[OK] polynomial_solver 模块可用')
except ImportError as e:
    print(f'[错误] polynomial_solver 模块导入失败: {e}')
    missing_deps.append('polynomial_solver')

print()

if missing_deps:
    print('=' * 60)
    print('  ❌ 依赖缺失！')
    print('=' * 60)
    print()
    print('缺少以下依赖包：')
    for dep in missing_deps:
        print(f'  - {dep}')
    print()
    print('请运行以下命令安装依赖：')
    print()
    print('  pip install flask flask-cors')
    print()
    print('或者使用 python -m pip：')
    print()
    print('  python -m pip install flask flask-cors')
    print()
    print('安装完成后，请重新运行此脚本。')
    print('=' * 60)
    print()
    
    if 'flask' in missing_deps:
        print('错误：flask 是必需的核心依赖，无法启动服务器。')
        print()
        input('按回车键退出...')
        sys.exit(1)

print('[步骤 2/4] 初始化Flask应用...')

app = Flask(__name__)

try:
    CORS(app)
    print('[OK] CORS 已启用')
except:
    print('[警告] CORS 未启用（flask-cors未安装）')
    print('       如果从不同域名访问可能会有跨域问题。')

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/api/solve', methods=['POST'])
def solve():
    try:
        data = request.get_json()
        
        if not data or 'coefficients' not in data:
            return jsonify({'error': '缺少系数参数'}), 400
        
        coefficients = data['coefficients']
        
        if not isinstance(coefficients, list):
            return jsonify({'error': '系数必须是列表格式'}), 400
        
        if len(coefficients) < 2:
            return jsonify({'error': '多项式至少需要2个系数'}), 400
        
        if len(coefficients) > 7:
            return jsonify({'error': '本求解器仅支持不高于6次的多项式'}), 400
        
        try:
            coefficients = [float(c) for c in coefficients]
        except (ValueError, TypeError):
            return jsonify({'error': '系数必须是数字'}), 400
        
        polynomial_str = PolynomialSolver.polynomial_to_string(coefficients)
        
        roots = PolynomialSolver.solve(coefficients)
        
        formatted_roots = []
        verification = []
        
        for root in roots:
            formatted_roots.append({
                'formatted': PolynomialSolver.format_root(root),
                'real': root.real,
                'imag': root.imag
            })
            
            value_at_root = PolynomialSolver._evaluate_polynomial(coefficients, root)
            verification.append(value_at_root.real if abs(value_at_root.imag) < 1e-10 else complex(value_at_root.real, value_at_root.imag))
        
        return jsonify({
            'polynomial': polynomial_str,
            'degree': len(coefficients) - 1,
            'roots': formatted_roots,
            'verification': [float(v) if isinstance(v, (int, float)) else {'real': v.real, 'imag': v.imag} for v in verification]
        })
        
    except ValueError as e:
        return jsonify({'error': str(e)}), 400
    except Exception as e:
        app.logger.error(f'求解错误: {str(e)}')
        return jsonify({'error': f'求解过程中发生错误: {str(e)}'}), 500

@app.errorhandler(404)
def page_not_found(e):
    return jsonify({'error': '页面未找到'}), 404

@app.errorhandler(500)
def internal_server_error(e):
    return jsonify({'error': '服务器内部错误'}), 500

if __name__ == '__main__':
    print('=' * 60)
    print('多项式求根工具 - Web服务')
    print('=' * 60)
    print()
    print('请确保已安装Flask: pip install flask')
    print()
    print('启动服务后，请在浏览器中访问: http://localhost:5000')
    print()
    print('=' * 60)
    print()
    
    template_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'templates')
    if not os.path.exists(template_dir):
        os.makedirs(template_dir)
        print(f'创建模板目录: {template_dir}')
    
    index_src = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'index.html')
    index_dst = os.path.join(template_dir, 'index.html')
    
    if os.path.exists(index_src):
        import shutil
        shutil.copy2(index_src, index_dst)
        print(f'复制HTML文件到模板目录')
    
    app.run(debug=True, host='0.0.0.0', port=5000)
