"""Read progress only. Completed earlier experiments are never imported."""
from pathlib import Path
import json,hashlib,os
root=Path('joint-laryngitis-real');root.mkdir(exist_ok=True)
f=root/'CaseOutcome.json';outcome=json.loads(f.read_text()) if f.exists() else {}
source=hashlib.sha256(Path('VoiceDiseaseModeling_JointWindows_Laryngitis.m').read_bytes()).hexdigest()
complete=bool(outcome.get('Complete')) and (root/'Final_Report.json').exists() and bool(list(root.rglob('COMPLETE.mat')))
folds=sum(1 for _ in root.rglob('Fold_*.mat'));patterns=sum(1 for _ in root.rglob('Pattern_*.mat'));states=sum(1 for _ in root.rglob('CoordinateState.mat'))
resumable=bool(outcome.get('PausedBudget')) or (not outcome and patterns+folds>0)
p=dict(Experiment='JointWindows_Laryngitis_v1',RunID=os.environ['GITHUB_RUN_ID'],SourceSHA=source,Complete=complete,CanResume=resumable,SavedCVFoldFiles=folds,SavedWindowPatternFiles=patterns,SavedCoordinatePartitions=states,Outcome=outcome)
(root/'Progress.json').write_text(json.dumps(p,indent=2));print(json.dumps(p,indent=2))
with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:f.write(f'\nJoint Laryngitis experiment: complete={complete}, patterns={patterns}, coordinate partitions={states}, CV fold files={folds}.\n')
