"""User-data for human15 M2: their population dose response, emulator engine, start cells from M1 stage A.
usage: ud_m2_gen.py EXTRA.tgz ARMS OUT TAG ENGINE [DEADMAN_MIN]"""
import os, sys, boto3
extra, arms, out, tag, eng = sys.argv[1:6]; dead = int(sys.argv[6]) if len(sys.argv) > 6 else 480
B = os.environ['BUCKET']; P = f'human15/{tag}'
s3 = boto3.client('s3', region_name='us-east-1'); g = s3.generate_presigned_url
s3.upload_file(extra, B, f'{P}/extra.tgz'); s3.upload_file(arms, B, f'{P}/arms.txt')
G = lambda k: g('get_object', Params={'Bucket': B, 'Key': k}, ExpiresIn=16 * 3600)
U = lambda k: g('put_object', Params={'Bucket': B, 'Key': f'{P}/{k}'}, ExpiresIn=16 * 3600)
open(out, 'w').write(f"""#!/bin/bash
shutdown -h +{dead}
exec > >(tee -a /var/log/h15.log > /dev/console) 2>&1
lg() {{ curl -sf -X PUT -T /var/log/h15.log '{U('log.txt')}' >/dev/null; }}
die() {{ echo "H15 $1 FAILED"; lg; shutdown -h now; exit 1; }}
echo "H15 boot $(date -u +%FT%TZ) cores=$(nproc --all)"
export HOME=/root OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p /work && cd /work && curl -sf -o b.tgz '{G('human3/c1/bundle.tgz')}' && tar -xzf b.tgz && rm b.tgz || die bundle
curl -sf -o m.tgz '{G('human15/b5/model.tgz')}' && tar -xzf m.tgz && rm m.tgz || die model
curl -sf -o e.tgz '{G(f'{P}/extra.tgz')}' && tar -xzf e.tgz && rm e.tgz || die extra
curl -sf -o s.tgz '{G('human15/m1/res_startstates.tgz')}' && tar -xzf s.tgz && rm s.tgz || die starts
curl -sf -o arms.txt '{G(f'{P}/arms.txt')}' || die arms
echo "H15 starts $(ls /work/startstates/start??.npz | wc -l) hist $(ls /work/startstates/*.g0mb.npz | wc -l)"; lg
export PYTHONPATH=/work/sp LD_LIBRARY_PATH=/work/libs
( while sleep 300; do echo "H15 progress $(date -u +%FT%TZ) $(tail -1 /work/m2.out)"; lg; done ) &
PROG=$!
/work/py/bin/python3.11 /work/m2_pop.py /work/arms.txt /work/startstates /work/out {eng} $(nproc --all) > /work/m2.out 2>&1
rc=$?; kill $PROG 2>/dev/null; tail -45 /work/m2.out; echo "H15 m2 rc=$rc $(date -u +%FT%TZ)"; lg
for try in 1 2 3; do code=$(curl -s -o /dev/null -w '%{{http_code}}' -X PUT -T /work/out/m2.json '{U('m2.json')}'); [ "$code" = 200 ] && break; sleep 5; done
echo "H15 put m2.json bytes=$(stat -c%s /work/out/m2.json) http=$code"
echo "H15 finished $(date -u +%FT%TZ)"; lg; sleep 20; poweroff
""")
print(out)
