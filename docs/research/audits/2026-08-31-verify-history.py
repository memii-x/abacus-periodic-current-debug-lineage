import ast, csv, json
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[5]
p = root / 'results/mos2_k_convergence/analyze_mos2_k_convergence.py'
tree = ast.parse(p.read_text(encoding='utf-8-sig'))
tree.body = [n for n in tree.body if not (isinstance(n, ast.Import) and any(a.name.startswith('matplotlib') for a in n.names)) and not isinstance(n, ast.If)]
ns = {'__file__': str(p), '__name__': 'audit_numeric_only'}
exec(compile(tree, str(p), 'exec'), ns)
data = {label: ns['load_case'](path) for label, path in ns['K_CASES'].items()}
fit_rows = list(csv.DictReader((p.parent / 'J_vs_dPdt_proportional_fit_0_25fs.csv').open(encoding='utf-8-sig')))
out = {'kmesh': []}
for row in fit_rows:
    case = data[row['kmesh']]
    mask = case['time_fs'] <= 25
    j, dp = case['j_y_c_m2_fs'][mask], case['dp_y_dt_c_m2_fs'][mask]
    alpha = float(dp @ j / (dp @ dp))
    np.testing.assert_allclose(alpha, float(row['alpha_through_origin']), rtol=1e-12)
    out['kmesh'].append({'k': row['kmesh'], 'alpha': alpha, 'records': len(j), 'end_fs': float(case['time_fs'][mask][-1])})
for row in csv.DictReader((p.parent / 'k_convergence_metrics.csv').open(encoding='utf-8-sig')):
    a, b = data[row['kmesh']], data[row['reference']]
    np.testing.assert_allclose(a['time_fs'], b['time_fs'], rtol=0, atol=1e-12)
    mask = a['time_fs'] <= 25
    x,y = a[row['quantity']][mask], b[row['quantity']][mask]
    actual = ns['rms'](x-y) / ns['rms'](y)
    np.testing.assert_allclose(actual, float(row['relative_rms']), rtol=1e-12, atol=1e-15)
out['k_convergence_rows_verified'] = 12
def numeric_module(path):
    tree = ast.parse(path.read_text(encoding='utf-8-sig'))
    tree.body = [n for n in tree.body if not (isinstance(n, ast.Import) and any(a.name.startswith('matplotlib') for a in n.names)) and not isinstance(n, ast.If) and not (isinstance(n, ast.Expr) and isinstance(n.value, ast.Call) and ast.unparse(n.value.func).startswith('matplotlib.'))]
    ns = {'__file__': str(path), '__name__': 'audit_numeric_only'}
    exec(compile(tree, str(path), 'exec'), ns)
    return ns

q = root / 'results/mos2_predictor_comparison/analyze_predictor_data.py'
pred = numeric_module(q)
count = 0
for row in csv.DictReader((q.parent / 'all_dt_scalar_metrics.csv').open(encoding='utf-8-sig')):
    dt = float(row['dt_fs'])
    tag = f'dt{round(dt * 1000):04d}'
    if dt in (0.025, 0.05, 0.1, 0.2):
        path, interval = pred['FINE_ROOT'] / tag, 0.2
    elif dt < 0.3:
        path, interval = q.parent / (tag + '_firstorder_tendfix'), dt
    else:
        path, interval = q.parent / (tag + '_firstorder'), dt
    actual = pred['metrics'](pred['load_case'](dt, path, interval))
    for k,v in actual.items():
        np.testing.assert_allclose(v, float(row[k]), rtol=1e-11, atol=1e-14)
    count += 1
out['predictor_scalar_rows_verified'] = count
for row in csv.DictReader((q.parent / 'predictor_pointwise_differences.csv').open(encoding='utf-8-sig')):
    dt = float(row['dt_fs']); tag = f'dt{round(dt*1000):04d}'
    a,b = [pred['load_case'](dt, q.parent / (tag+suffix), dt) for suffix in ('', '_firstorder')]
    for k,v in pred['predictor_difference'](a,b).items():
        np.testing.assert_allclose(v, float(row[k]), rtol=1e-11, atol=1e-14)
out['predictor_difference_rows_verified'] = 6

h = numeric_module(root / 'results/erf_cutoff_scan_results/analyze_erf_cutoff_scan.py')
cases = {dt: h['load_case']('1e-4', dt, name) for dt,name in {0.05:'dt005_E1e7Vm_c1e4_allobs',0.1:'dt010_E1e7Vm_c1e4',0.15:'dt015_E1e7Vm_c1e4'}.items()}
curves = {dt:h['interpolate_case'](c) for dt,c in cases.items()}
u = h['COMMON_U']; j0=(4*curves[.05]['j']-curves[.1]['j'])/3
p0=(4*curves[.05]['p']-curves[.1]['p'])/3
dp0=np.gradient(p0,u,edge_order=2)
active=(u>=h['ACTIVE_U'][0]) & (u<=h['ACTIVE_U'][1]) & (abs(dp0)>=.01*max(abs(dp0)))
alpha=h['origin_slope'](dp0[active],j0[active])
ratio=float(np.trapezoid(j0,u)/(p0[-1]-p0[0]))
error=100*h['rms'](j0[active]-dp0[active])/max(abs(dp0[active]))
np.testing.assert_allclose([alpha,ratio,error],[.7939127603959429,.8103372048615525,11.423326873658299],rtol=1e-11)
out['hfo2_curve_extrapolation']={'alpha':alpha,'integral_ratio':ratio,'rms_percent':error}
out['hfo2_raw_alpha']={dt:c['alpha'] for dt,c in cases.items()}
print(json.dumps(out, indent=2))
