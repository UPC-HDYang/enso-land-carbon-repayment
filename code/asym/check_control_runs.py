"""Recompute the global control-run slopes and asymmetry ratios from distributed CMIP6 series."""
import json
import math

import asym_lib


def main():
    asym_lib.check()
    recorded = json.loads((asym_lib.io.ROOT / 'analysis/asym_esm.json').read_text())
    completed = {name: result for name, result in recorded['models'].items() if 'C2_global' in result}
    for model, result in completed.items():
        series = asym_lib.picontrol(model, result['piControl_member'])
        fit = asym_lib.asym_point(series['a']['global_land_PgC'], series['N'])
        for label in ('c_plus', 'c_minus', 'rho'):
            expected = result['C2_global'][label]
            if expected is None:
                if fit[label] is not None and math.isfinite(fit[label]):
                    raise ValueError(f'{model} {label}: expected an undefined value')
            elif not math.isclose(fit[label], expected, rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError(f'{model} {label}: {fit[label]} vs {expected}')
    print(f"Verified control-run slopes and ratios for {len(completed)} models.")


if __name__ == '__main__':
    main()
