"""Keep only the species the M1 judge reads (the full 935-species trajectory is not uploaded)."""
import sys, numpy as np
KEEP = ['Mb', 'ppERK', 'ppAKT', 'PARP', 'cPARP', 'E', 'INS', 'trame_MEK', 'alpel_PI3KC1', 'alpel_PI3K1',
        'palbo_Md', 'nerat_E1', 'nerat_E2', 'nerat_E4']
src, dst = sys.argv[1:3]
z = np.load(src); n = [str(v) for v in z['names']]; idx = [n.index(k) for k in KEEP]
np.savez_compressed(dst, t=z['t'], x=z['x'][:, idx], names=np.array(KEEP), seed=z['seed'], dead_at=z['dead_at'],
                    wall=z['wall'], t_sge=z['t_sge'], t_ode=z['t_ode'], steps=z['steps'])
