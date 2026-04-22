from flask import Flask, render_template, request, jsonify, send_from_directory
from flask_cors import CORS
from polynomial_solver import PolynomialSolver
import os
import sys

app = Flask(__name__)
CORS(app)

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/static/<path:filename>')
def static_files(filename):
    return send_from_directory('static', filename)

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
