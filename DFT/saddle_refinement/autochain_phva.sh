#!/bin/sh
# Auto-chain: when a C6 DIMER converges (or its job leaves the queue with a
# converged-enough gradient), build + submit the verification PHVA on its final
# geometry. Survives the Claude session via nohup. Logs to autochain.log.
# One-shot per material: touches tsdimer*/CHAINED to avoid double submission.
RUNS=/gs/fs/tga-harada/Moin/HTP_MOF/mof_dft/Review_one/new_calc/R2-2_cineb_kinetics/runs
LOG=$RUNS/../autochain.log
CHECK_EXE=/apps/t4/rhel9/free/cp2k/2024.1/gcc11.4.1/cuda12.3.2/exe/local/cp2k.ssmp

log() { echo "$(date '+%m-%d %H:%M') $*" >> $LOG; }

submit_phva() {
  mat=$1; band=$2; dimer=$3
  src=$RUNS/$mat/$band
  dst=$src/tsfreq_auto_$(basename $dimer)
  mkdir -p $dst
  cp $src/tsfreq/ts_freq.subsys $src/tsfreq/cell.cif $src/tsfreq/kinds_only.inc $dst/
  sed "s/Climbing image: replica.*/auto-chained PHVA on converged $dimer geometry/" \
      $src/tsfreq/ts_freq.inp > $dst/ts_freq.inp
  cp $src/$dimer/ts_dimer-RESTART.wfn $dst/ts_freq-RESTART.wfn 2>/dev/null
  python3 - "$src/$dimer/ts_dimer-pos-1.xyz" "$dst/ts_final.xyz" <<'EOF'
import sys
lines=open(sys.argv[1]).readlines(); n=int(lines[0].split()[0]); nl=n+2
nfr=len(lines)//nl
open(sys.argv[2],'w').writelines(lines[(nfr-1)*nl:nfr*nl])
EOF
  sed "s/-N r22ts_.*/-N r2fa_${mat}_$(basename $dimer | sed 's/tsdimer//;s/^_//;s/^$/m/')/" \
      $src/tsfreq/job.sh > $dst/job.sh
  cd $dst || return 1
  if $CHECK_EXE --check ts_freq.inp 2>&1 | grep -q SUCCESS; then
    out=$(qsub -g tga-harada job.sh 2>&1)
    log "SUBMITTED PHVA for $mat/$dimer: $out"
    touch $src/$dimer/CHAINED
  else
    log "INPUT CHECK FAILED for $mat/$dimer"
  fi
}

# material : band : dimer-dir : SGE job id
watchlist="91692c9:s4_to_s5_band:tsdimer_r6:8358551
91692c9:s4_to_s5_band:tsdimer_r8:8358553
74ace65:s4_to_s5_band:tsdimer_r9:8354640
74ace65:s4_to_s5_band:tsdimer_r7:8354639
74ace65:s4_to_s5_band:tsdimer:8353768
0e64acd:s4_to_s5_band:tsdimer:8353769
07c07d3:s4_to_s5_band2:tsdimer:8353770"

log "autochain started (pid $$)"
while true; do
  live=0
  for w in $watchlist; do
    mat=${w%%:*}; rest=${w#*:}; band=${rest%%:*}; rest2=${rest#*:}
    dimer=${rest2%%:*}; jid=${rest2#*:}
    d=$RUNS/$mat/$band/$dimer
    [ -f "$d/CHAINED" ] && continue
    o=$d/ts_dimer.out
    [ -f "$o" ] || continue
    live=1
    if grep -q "GEOMETRY OPTIMIZATION COMPLETED" $o 2>/dev/null; then
      log "CONVERGED: $mat/$dimer"
      submit_phva $mat $band $dimer
      continue
    fi
    # fallback: job left queue (crash/timeout) -> chain anyway if grad was decent
    if ! qstat 2>/dev/null | awk '{print $1}' | grep -qx "$jid"; then
      lastgrad=$(grep "Max. gradient" $o | tail -1 | awk '{print $4}')
      ok=$(python3 -c "print(1 if float('$lastgrad' or 1) < 0.002 else 0)" 2>/dev/null)
      if [ "$ok" = "1" ]; then
        log "JOB GONE but grad $lastgrad < 0.002: chaining $mat/$dimer anyway"
        submit_phva $mat $band $dimer
      else
        log "JOB GONE, grad $lastgrad too high: $mat/$dimer needs manual restart"
        touch $d/CHAINED   # stop re-logging; manual intervention needed
      fi
    fi
  done
  [ $live -eq 0 ] && { log "nothing left to watch; exiting"; exit 0; }
  sleep 600
done
