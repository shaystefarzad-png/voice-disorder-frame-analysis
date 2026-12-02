from pathlib import Path
import json,os,hashlib
root=Path('final-complete-real/disease_2');root.mkdir(parents=True,exist_ok=True)
f=root/'CaseOutcome_D1.json';o=json.loads(f.read_text()) if f.exists() else {}
folds=sum(1 for _ in root.glob('Repeat_001/*/D1_FS/**/Fold_*.mat'));complete=bool(o.get('Complete')) and bool(list(root.rglob('COMPLETE.mat'))) and (root/'Final_Report.json').exists()
p=dict(Disease='Hyperfunktionelle',Design='D1_FS',SourceSHA=hashlib.sha256(Path('VoiceDiseaseModeling_Design1_HyperResume.m').read_bytes()).hexdigest(),Complete=complete,CanResume=bool(o.get('PausedBudget')) or (not o and folds>0),SavedD1FoldFiles=folds,Outcome=o)
(root/'Hyper_D1_Progress.json').write_text(json.dumps(p,indent=2));print(json.dumps(p,indent=2))
with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:f.write(f'\nHyper fixed D1: complete={complete}; saved D1 fold files={folds}.\n')
