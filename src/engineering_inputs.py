"""Engineering comparison and numerical safeguards for the two-rate closure."""
import ast
import hashlib
import json
from math import pi
from pathlib import Path
import channel_moments as C

CODE = Path(__file__).resolve().parent
RESULTS = C.OUT


def denominator_floor(filename, function, variable):
    """Read the floor in the production np.maximum(variable, floor) call."""
    tree = ast.parse((CODE / filename).read_text())
    scope, = [node for node in ast.walk(tree)
              if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name == function]
    values = {ast.literal_eval(call.args[1]) for call in ast.walk(scope)
              if isinstance(call, ast.Call) and ast.unparse(call.func) == 'np.maximum'
              and ast.unparse(call.args[0]) == variable}
    floor, = values
    return floor


def main():
    # Primary measurement: Y. Wang and K. Vafai, Experimental Heat Transfer 12 (1999).
    # pp. 3–4 give the geometry and applied boundary condition; p. 6 and Fig. 2
    # report the independent surface observations for the flush-mounted case.
    apparatus = dict(width_mm=30, clear_gap_mm=95, full_height_mm=39.75,
                     heaters=4, plate_spread_limit_K=0.1,
                     boundary='constant heat flux supplied to thin-film heaters beneath copper plates',
                     geometry_pages=[3, 4], surface_figure=2, surface_page=6,
                     doi='10.1080/089161599269780')
    pitch = apparatus['width_mm'] + apparatus['clear_gap_mm']
    apparatus.update(pitch_mm=pitch, kh=pi*apparatus['full_height_mm']/pitch)
    filename = 'prediction_scores_re_tau_395.json'
    f = RESULTS/filename
    case = json.loads(f.read_text())['cases']['wall_dev_k1']
    wave = dict(source=filename, sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
                case='wall_dev_k1', kh=case['kh'],
                constant_ratio=case['REL-CONST|amplitude_x'], profile_ratio=case['REL-CONV|amplitude_x'])
    floor_x = denominator_floor('predictions.py', 'ConstantCalibration', 'R[0, 0]')
    floor_y = denominator_floor('predictions.py', 'ConstantCalibration', 'self.nu_t')
    assert floor_x == floor_y
    shear = denominator_floor('rate_laws_and_prediction.py', 'eddy_viscosity', 'S')
    record = dict(apparatus=apparatus, dns=wave, modulated_rate_floor=floor_x, uniform_shear_floor=shear)
    path = RESULTS/'engineering_inputs.json'
    path.write_text(json.dumps(record, indent=2)+'\n')


if __name__ == '__main__':
    main()
