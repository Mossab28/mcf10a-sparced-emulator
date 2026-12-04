"""User-data for human15 build: compile LINRES_m on the VM with the bundle's AMICI, self-test, upload model.tgz."""
import os, sys, boto3
extra, out, tag = sys.argv[1:4]; dead = 60
B = os.environ['BUCKET']
s3 = boto3.client('s3', region_name='us-east-1'); g = s3.generate_presigned_url
s3.upload_file(extra, B, f'human15/{tag}/extra.tgz')
gb = g('get_object', Params={'Bucket': B, 'Key': 'human3/c1/bundle.tgz'}, ExpiresIn=6 * 3600)
ge = g('get_object', Params={'Bucket': B, 'Key': f'human15/{tag}/extra.tgz'}, ExpiresIn=6 * 3600)
pl = g('put_object', Params={'Bucket': B, 'Key': f'human15/{tag}/log.txt'}, ExpiresIn=6 * 3600)
pm = g('put_object', Params={'Bucket': B, 'Key': f'human15/{tag}/model.tgz'}, ExpiresIn=6 * 3600)
open(out, 'w').write(f"""#!/bin/bash
shutdown -h +{dead}
exec > >(tee -a /var/log/h15.log > /dev/console) 2>&1
lg() {{ curl -sf -X PUT -T /var/log/h15.log '{pl}' >/dev/null; }}
die() {{ echo "H15 $1 FAILED"; lg; shutdown -h now; exit 1; }}
echo "H15 boot $(date -u +%FT%TZ) cores=$(nproc --all)"
export DEBIAN_FRONTEND=noninteractive HOME=/root OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
apt-get update -qq && apt-get install -y -qq build-essential cmake ninja-build libopenblas-dev libhdf5-dev >/dev/null || die apt
echo "H15 toolchain $(g++ --version | head -1) | $(cmake --version | head -1)"; lg
mkdir -p /work && cd /work && curl -sf -o b.tgz '{gb}' && tar -xzf b.tgz && rm b.tgz || die bundle
curl -sf -o e.tgz '{ge}' && tar -xzf e.tgz && rm e.tgz || die extra
export PYTHONPATH=/work/sp LD_LIBRARY_PATH=/work/libs
( /work/py/bin/python3.11 -m pip --version || /work/py/bin/python3.11 -m ensurepip ) >/dev/null 2>&1
/work/py/bin/python3.11 -m pip install -q --target /work/bt cmake-build-extension setuptools wheel ninja "swig==4.5.1" > /work/pip.log 2>&1 || {{ tail -5 /work/pip.log; die pip; }}
echo "H15 build-only packages: $(ls /work/bt | grep -iE 'cmake|setuptools' | tr '\n' ' ')"
export PATH=/work/bt/bin:$PATH; echo "H15 swig $(swig -version | grep Version)"; T0=$(date +%s); BLAS_LIBS="-lopenblas -lgomp" PYTHONPATH=/work/sp:/work/bt /work/py/bin/python3.11 /work/build_linres.py > /work/build.log 2>&1; rc=$?
tail -20 /work/build.log; echo "H15 build rc=$rc in $(( $(date +%s)-T0 )) s"; lg
[ $rc = 0 ] || die build
echo "H15 linked: $(readelf -d /work/ext/model/LINRES_m/SPARCED/_SPARCED*.so | grep NEEDED | sed 's/.*\[//; s/\]//' | tr '\n' ' ')"
P=/work/py/bin/python3.11
$P /work/run_linres.py --seed 1 --hours 0.5 --stim E=3.308,INS=1721.76 --out /work/st1.npz --xout /work/x1.npz || die selftest_nodrug
$P /work/run_linres.py --seed 1 --hours 0.5 --x0 /work/x1.npz --drug trame_EC --dose_nm 100 --out /work/st2.npz || die selftest_drug
$P - <<'PY' || die selftest_binding
import numpy as np
z=np.load('/work/st2.npz'); n=[str(v) for v in z['names']]; x=z['x']
for s in ('trame_EC','trame_IC','trame_MEK'): print('H15 check', s, float(x[0,n.index(s)]), '->', float(x[-1,n.index(s)]))
assert x[-1,n.index('trame_MEK')] > 0, 'drug never bound MEK'
PY
$P /work/run_linres.py --seed 1 --hours 2 --stim E=3.308,INS=1721.76 --sched 7200:150,300 --sub 30 --out /work/st3.npz || die selftest_emulator
echo "H15 selftest ok $(date -u +%FT%TZ)"; lg
tar -czf /root/model.tgz -C /work ext/model/LINRES_m && code=$(curl -s -o /dev/null -w '%{{http_code}}' -X PUT -T /root/model.tgz '{pm}')
echo "H15 model.tgz bytes=$(stat -c%s /root/model.tgz) http=$code"
echo "H15 finished $(date -u +%FT%TZ)"; lg; sleep 15; poweroff
""")
print(out)
