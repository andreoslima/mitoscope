"""Reproducible extraction; scientific bodies unchanged unless noted in docs."""
import ast
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def text(name):return (ROOT/'baseline'/name).read_text()
def part(s,a,b):return ''.join(s.splitlines(keepends=True)[a-1:b])
r=text('recover_v18.py'); m=text('mitobox_v13.py')
# Drop GUI dependencies and legacy acquisition orchestration; keep all recognizers and exports.
rout=part(r,1,4)+part(r,7,15)+'import xlsxwriter\n'+part(r,35,58)+'\n'+part(r,227,820)+'\nclass Query:\n'+part(r,1165,1195)+'\n'
# Prevent spreadsheet formula evaluation of external strings (transport safety, no science change).
rout=rout.replace("engine='xlsxwriter')", "engine='xlsxwriter', engine_kwargs={'options': {'strings_to_formulas': False, 'strings_to_urls': False}})")
# Recover taxonomy and PubMed use the unchanged original logic; worker tracks request failures.
for node in ast.walk(ast.parse(r)):
 if isinstance(node,ast.Assign) and any(isinstance(t,ast.Attribute) and t.attr=='cols' for t in node.targets):
  rout+='\nCOLUMNS = '+repr(ast.literal_eval(node.value))+'\n';break
mout=part(m,1,57)+part(m,65,2272)+'\n'
# MDS errors were silently swallowed; surface warning, preserving calculation.
mout=mout.replace('        except Exception:\n            pass\n    return paths\n', '        except Exception as exc:\n            warnings.warn("NMDS falhou: " + type(exc).__name__)\n    return paths\n')
# sklearn 1.8 renamed the nonmetric switch and dissimilarity parameter.
mout=mout.replace('metric=False, dissimilarity="precomputed"', 'metric_mds=False, metric="precomputed"')
# Fail explicitly if original lower DPI floor cannot respect pixel budget (infrastructure safety).
mout=mout.replace('    safe_dpi = safe_render_dpi(fig_w, fig_h, requested_dpi)\n', '    safe_dpi = safe_render_dpi(fig_w, fig_h, requested_dpi)\n    if Path(out).suffix.lower() in {".png", ".tiff", ".tif", ".jpg", ".jpeg"} and fig_w * fig_h * safe_dpi ** 2 > MAX_RENDER_PIXELS:\n        raise ValueError("Figura raster excede o limite de 45 milhões de pixels mesmo a 72 DPI; reduza amostras ou use SVG/PDF.")\n')
# Stop openpyxl formula injection in externally supplied labels.
mout=mout.replace('            ws.append([row.get(k, "") for k in keys])','            ws.append([row.get(k, "") for k in keys])\n            for cell in ws[ws.max_row]:\n                if cell.data_type == "f": cell.data_type = "s"')
mout=mout.replace('        ws.append(keys)', '        ws.append(keys)\n        for cell in ws[1]:\n            if cell.data_type == "f": cell.data_type = "s"')
# Retain exact GUI generation method as a headless orchestration adapter.
mout+='\nclass Generation:\n'+part(m,3078,3092)+part(m,3290,3486)+'\n'
for name,s in [('recover',rout),('mitobox',mout)]:
 compile(s,name,'exec');(ROOT/'app'/'engines'/f'{name}.py').write_text(s)
