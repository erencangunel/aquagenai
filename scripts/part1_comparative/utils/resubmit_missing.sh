#!/bin/bash
# resubmit_missing.sh — 3 yeni tür (task_id 1626-2139) için IPS/eggNOG/HMMER
# eksik chunk'ları hesaplar, QOS budget altında kalanları gönderir. Idempotent.
set -uo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
M=$RESULTS/manifests/chunks.tsv
A=$RESULTS/annotations
BUDGET=360
LO=1626; HI=2139

qnow(){ squeue -u "$USER" -h -r 2>/dev/null | wc -l; }

# tool -> (outdir pattern, done-test). done chunk = çıktı dosyası mevcut
# eggNOG: $A/eggnog/{sp}/chunk_{cid}.faa.emapper.annotations
# HMMER : $A/hmmer/{sp}/chunk_{cid}.faa.tbl
# IPS   : $A/interpro/{sp}/chunk_{cid}.faa.tsv
missing_ids(){  # $1=tool
  local tool=$1
  awk -F'\t' -v lo=$LO -v hi=$HI -v tool=$tool -v A=$A '
    NR>1 && $1>=lo && $1<=hi {
      sp=$2; cid=$3; sub(/\.faa$/,"",cid); tid=$1
      if(tool=="ips")  f=A"/interpro/"sp"/chunk_"cid".faa.tsv"
      if(tool=="egg")  f=A"/eggnog/"sp"/chunk_"cid".faa.emapper.annotations"
      if(tool=="hmm")  f=A"/hmmer/"sp"/chunk_"cid".faa.tbl"
      cmd="test -s \""f"\" && echo Y || echo N"; cmd|getline r; close(cmd)
      if(r=="N") print tid
    }' "$M"
}

declare -A SCRIPT=( [ips]=faz1_interproscan.sh [egg]=faz1_eggnog.sh [hmm]=faz1_hmmer.sh )
cd ${AQUAGENAI_WORK_ROOT}/scripts

for tool in egg hmm ips; do
  ids=$(missing_ids $tool | sort -n)
  nmiss=$(echo "$ids" | grep -c . || true)
  echo "[$tool] eksik=$nmiss"
  [[ $nmiss -eq 0 ]] && continue
  cur=$(qnow); room=$(( BUDGET - cur ))
  [[ $room -le 0 ]] && { echo "[$tool] kuyruk dolu ($cur), atlanıyor"; continue; }
  # room kadar id al, virgüllü array yap (%40 throttle)
  send=$(echo "$ids" | head -n $room | paste -sd, -)
  [[ -z "$send" ]] && continue
  jid=$(sbatch --parsable --array=${send}%40 ${SCRIPT[$tool]} 2>err.tmp)
  if [[ -n "$jid" ]]; then
     nsent=$(echo "$send" | tr ',' '\n' | grep -c .)
     echo "[$tool] gönderildi job=$jid n=$nsent (kuyruk ${cur}->$((cur+nsent)))"
  else
     echo "[$tool] SUBMIT FAIL: $(cat err.tmp)"
  fi
done
echo "QUEUE_NOW=$(qnow)"
