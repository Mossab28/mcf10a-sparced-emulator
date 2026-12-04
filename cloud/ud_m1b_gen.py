"""User-data for human15 M1b (start states downloaded from M1, no stage A; exact/exactB first, emulator last). Derived from ud_m1_gen.py:
emulator fidelity on the LinResSims drug model). Stage A then stage B on one VM;
one archive per (arm, engine) after the run, HTTP code logged and retried (human4-r2b pattern).
usage: ud_m1_gen.py EXTRA.tgz JOBS_A JOBS_B OUT TAG [DEADMAN_MIN]"""
import os, sys, boto3
extra, ja, jb, out, tag = sys.argv[1:6]; dead = int(sys.argv[6]) if len(sys.argv) > 6 else 300
B = os.environ['BUCKET']; P = f'human15/{tag}'
GROUPS = sorted(set(f"{l.split()[0]}__{l.split()[1]}" for l in open(jb) if l.strip()))
s3 = boto3.client('s3', region_name='us-east-1'); g = s3.generate_presigned_url
for f, k in ((extra, 'extra.tgz'), (ja, 'jobsA.txt'), (jb, 'jobsB.txt')):
    s3.upload_file(f, B, f'{P}/{k}')
ups = "declare -A UP\n" + "".join(
    f"UP['{a}']='{g('put_object', Params={'Bucket': B, 'Key': f'{P}/res_{a}.tgz'}, ExpiresIn=14 * 3600)}'\n" for a in GROUPS)
s3.put_object(Bucket=B, Key=f'{P}/ups.sh', Body=ups.encode())
G = lambda k: g('get_object', Params={'Bucket': B, 'Key': k}, ExpiresIn=14 * 3600)
pl = g('put_object', Params={'Bucket': B, 'Key': f'{P}/log.txt'}, ExpiresIn=14 * 3600)
pt = g('put_object', Params={'Bucket': B, 'Key': f'{P}/times.txt'}, ExpiresIn=14 * 3600)
open(out, 'w').write(f"""#!/bin/bash
shutdown -h +{dead}
exec > >(tee -a /var/log/h15.log > /dev/console) 2>&1
lg() {{ curl -sf -X PUT -T /var/log/h15.log '{pl}' >/dev/null; }}
die() {{ echo "H15 $1 FAILED"; lg; shutdown -h now; exit 1; }}
echo "H15 boot $(date -u +%FT%TZ) cores=$(nproc --all)"
export HOME=/root OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p /work && cd /work && curl -sf -o b.tgz '{G('human3/c1/bundle.tgz')}' && tar -xzf b.tgz && rm b.tgz || die bundle
curl -sf -o m.tgz '{G('human15/b5/model.tgz')}' && tar -xzf m.tgz && rm m.tgz || die model
curl -sf -o e.tgz '{G(f'{P}/extra.tgz')}' && tar -xzf e.tgz && rm e.tgz || die extra
curl -sf -o jobsA.txt '{G(f'{P}/jobsA.txt')}' && curl -sf -o jobsB.txt '{G(f'{P}/jobsB.txt')}' && curl -sf -o ups.sh '{G(f'{P}/ups.sh')}' || die inputs
export PYTHONPATH=/work/sp LD_LIBRARY_PATH=/work/libs
PY=/work/py/bin/python3.11
$PY /work/run_linres.py --seed 1 --hours 0.25 --stim E=3.308,INS=1721.76 --out /work/st.npz --xout /work/stx.npz | grep '^seed' || die selftest_exact
$PY /work/run_linres.py --seed 1 --hours 0.25 --x0 /work/stx.npz --drug palbo_EC --dose_nm 100 --sched 7200:150,300 --sub 30 --out /work/st2.npz | grep '^seed' || die selftest_emu_drug
echo "H15 selftest ok $(date -u +%FT%TZ)"; lg
mkdir -p /work/S /work/R; touch /work/times.txt
( while sleep 300; do echo "H15 progress $(date -u +%FT%TZ) done=$(wc -l < /work/times.txt)"; lg; done ) &
PROG=$!
cat > /work/jobA.sh <<'JOB'
#!/bin/bash
c=$1; s=$2; h=$3; P=/work/py/bin/python3.11
$P /work/run_linres.py --seed $s --hours 48 --out /work/S/$c.pre.npz --xout /work/S/$c.prex.npz > /work/S/$c.pre.txt 2>&1
$P /work/run_linres.py --seed $((s+500000)) --hours $h --x0 /work/S/$c.prex.npz --stim E=3.308,INS=1721.76 --out /work/S/$c.g0.npz --xout /work/S/$c.npz > /work/S/$c.g0.txt 2>&1
$P -c "import numpy as np; z=np.load('/work/S/$c.g0.npz'); n=[str(v) for v in z['names']]; np.savez('/work/S/$c.g0mb.npz', t=z['t'], mb=z['x'][:, n.index('Mb')])"
rm -f /work/S/$c.pre.npz /work/S/$c.g0.npz
echo "A $c $(grep '^seed' /work/S/$c.g0.txt)" >> /work/times.txt
exit 0
JOB
cat > /work/jobB.sh <<'JOB'
#!/bin/bash
arm=$1; eng=$2; c=$3; s=$4; sp=$5; nm=$6; P=/work/py/bin/python3.11
d=/work/R/${{arm}}__$eng; mkdir -p $d
DR=""; [ "$sp" != "-" ] && DR="--drug $sp --dose_nm $nm"
EN=""; [ "$eng" = emu ] && EN="--sched 7200:150,300 --sub 30"
[ -f /work/S/$c.npz ] || {{ echo "B $arm $eng $c NOSTART" >> /work/times.txt; exit 0; }}
$P /work/run_linres.py --seed $s --hours 72 --x0 /work/S/$c.npz $DR $EN --out /tmp/$arm.$eng.$c.npz > $d/$c.txt 2>&1
$P /work/reduce.py /tmp/$arm.$eng.$c.npz $d/$c.npz && rm -f /tmp/$arm.$eng.$c.npz
echo "B $arm $eng $c $(grep '^seed' $d/$c.txt)" >> /work/times.txt
exit 0
JOB
chmod +x /work/jobA.sh /work/jobB.sh
curl -sf -o ss.tgz '{G('human15/m1/res_startstates.tgz')}' && tar -xzf ss.tgz -C /work && cp /work/startstates/* /work/S/ || die startstates
echo "H15 stageA done $(date -u +%FT%TZ) starts=$(ls /work/S/start??.npz 2>/dev/null | wc -l)"; lg
# longest jobs first: exact before emulator
(grep -v ' emu ' jobsB.txt; grep ' emu ' jobsB.txt) | xargs -P $(nproc --all) -L 1 /work/jobB.sh
kill $PROG 2>/dev/null; wait $PROG 2>/dev/null
echo "H15 all done $(date -u +%FT%TZ) done=$(wc -l < /work/times.txt)"; lg
source /work/ups.sh; nok=0; nfail=0
mkdir -p /work/R/startstates && cp /work/S/start??.npz /work/S/*.g0mb.npz /work/S/*.txt /work/R/startstates/ 2>/dev/null
for a in $(printf '%s\\n' "${{!UP[@]}}" | sort); do
  [ -d /work/R/$a ] || {{ echo "H15 put $a MISSING_DIR"; nfail=$((nfail+1)); continue; }}
  tar -czf /root/res_$a.tgz -C /work/R $a || {{ echo "H15 TAR FAIL $a"; nfail=$((nfail+1)); continue; }}
  sz=$(stat -c%s /root/res_$a.tgz); n=$(ls /work/R/$a/*.npz 2>/dev/null | wc -l)
  for try in 1 2 3; do code=$(curl -s -o /dev/null -w '%{{http_code}}' -X PUT -T /root/res_$a.tgz "${{UP[$a]}}"); [ "$code" = 200 ] && break; sleep 5; done
  echo "H15 put $a cells=$n bytes=$sz http=$code try=$try$( [ "$code" = 200 ] || echo '  <-- FAILED' )"
  [ "$code" = 200 ] && nok=$((nok+1)) || nfail=$((nfail+1)); rm -f /root/res_$a.tgz
done
code=$(curl -s -o /dev/null -w '%{{http_code}}' -X PUT -T /work/times.txt '{pt}'); echo "H15 times http=$code"
echo "H15 finished $(date -u +%FT%TZ) groups_ok=$nok groups_failed=$nfail"; lg; sleep 20; poweroff
""")
print(out, len(GROUPS), 'groups')
