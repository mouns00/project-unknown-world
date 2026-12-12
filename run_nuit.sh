#!/data/data/com.termux/files/usr/bin/bash
# Lance la recherche jusqu'a 9h30, ecran eteint possible. Reprend tout seul ou il s'est arrete.
cd "$(dirname "$0")"
termux-wake-lock 2>/dev/null
FIN=$(date -d "09:30" +%s); [ $FIN -lt $(date +%s) ] && FIN=$((FIN+86400))
while [ $(date +%s) -lt $FIN ]; do
  python search.py $((FIN-$(date +%s))) >> journal.txt 2>&1 || sleep 60
done
python bilan.py > BILAN.txt; termux-notification -t "PUW : nuit terminee" -c "$(head -3 BILAN.txt)" 2>/dev/null
termux-wake-unlock 2>/dev/null
