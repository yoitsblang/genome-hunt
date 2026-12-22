"""List public PRIDE files of one type: pride_list.py ACCESSION .ext"""
import subprocess,json,sys
a,ext=sys.argv[1:3]
for pg in range(12):
    d=json.loads(subprocess.run(['curl','-s','--max-time','60',f'https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{a}/files?pageSize=100&page={pg}'],capture_output=True,text=True,encoding='utf8').stdout or '[]')
    for f in d:
        if f['fileName'].lower().endswith(ext): print(f.get('fileSizeBytes',0),f['fileName'],f['publicFileLocations'][0]['value'].split('ebi.ac.uk')[1].lstrip(':'))
    if len(d)<100: break
