#!/bin/bash
# One-line status of the GOTM processes on this node (run inside a job, e.g. srun --overlap -N1 -n1 -w <node>):
# how many run, on how many distinct cores (psr), their CPU use and process states. Tells apart:
#   %CPU ~100 on ~as many cores as processes  -> CPU-bound: runs are slow in themselves
#   few distinct cores, %CPU low              -> processes share cores (pinning/affinity)
#   many in state D, %CPU low                 -> waiting on the file system (I/O)
# Also the node's cores/threads and load, and the CPU affinity the GOTM processes inherited.
h=$(hostname -s)
cores=$(nproc --all); tpc=$(lscpu 2>/dev/null | awk -F: '/Thread\(s\) per core/{gsub(/ /,"",$2);print $2}')
load=$(cut -d' ' -f1-3 /proc/loadavg)
ps -C gotm -o pid=,psr=,pcpu=,stat=,etimes= 2>/dev/null > /tmp/ns_$$.txt
n=$(wc -l < /tmp/ns_$$.txt)
if [ "$n" -eq 0 ]; then echo "  $h: cores $cores (threads/core ${tpc:-?}), load $load; no gotm processes"; rm -f /tmp/ns_$$.txt; exit 0; fi
awk -v h="$h" -v c="$cores" -v t="${tpc:-?}" -v l="$load" '
  {n++; cpu+=$3; if(min==""||$3<min)min=$3; if($3>max)max=$3; psr[$2]=1; st[substr($4,1,1)]++}
  END{np=0; for(p in psr)np++; s=""; for(k in st)s=s k ":" st[k] " ";
      printf "  %s: cores %s (threads/core %s), load %s; %d gotm on %d distinct cores; %%CPU mean %.0f (min %.0f, max %.0f); states %s\n",
             h,c,t,l,n,np,cpu/n,min,max,s}' /tmp/ns_$$.txt
p=$(head -1 /tmp/ns_$$.txt | awk '{print $1}')
[ -n "$p" ] && echo "    affinity of one gotm: $(taskset -cp "$p" 2>/dev/null | sed 's/.*: //')"
rm -f /tmp/ns_$$.txt
