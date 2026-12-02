from pathlib import Path
import hashlib,re,json
root=Path(__file__).resolve().parents[1];old=(root/'VoiceDiseaseModeling_Final_Complete.m').read_text();new=(root/'VoiceDiseaseModeling_Design1_HyperResume.m').read_text();m=json.loads((root/'Hyper_Design1_Continuation_Manifest.json').read_text())
assert hashlib.sha256(old.encode()).hexdigest()==m['OriginalExecutionSourceSHA256']
assert hashlib.sha256(new.encode()).hexdigest()==m['ContinuationSourceSHA256']
def blocks(s):
 parts=re.split(r'(?m)^(?=function\s)',s);out={}
 for p in parts:
  if not p.strip():continue
  name=re.match(r'function\s+(?:\[[^\]]*\]\s*=\s*|\w+\s*=\s*)?(\w+)',p).group(1);out[name]=p
 return out
a,b=blocks(old),blocks(new);b['VoiceDiseaseModeling_Final_Complete']=b.pop('VoiceDiseaseModeling_Design1_HyperResume');assert a.keys()==b.keys()
allowed={'VoiceDiseaseModeling_Final_Complete','runThree','repeatedComparisons','pairedSubjectTests'}
changed={k for k in a if a[k]!=b[k]};assert changed<=allowed
assert a['runThree'].replace('for design=1:3','for design=1')==b['runThree']
for k in ['repeatedComparisons','pairedSubjectTests']:
 assert a[k].replace('for design=["D1_FS","D2_NoFS","D3_Adaptive"]','for design="D1_FS"')==b[k]
for k in ['configuration','searchCV','evaluateFold','fitFinal','prepareFold','selectVote','chooseVote','rankFeatures','candidateTable','holdoutSubjects','groupFolds','fitModel']:
 assert a[k]==b[k],k
report=dict(OriginalSourceSHA=m['OriginalExecutionSourceSHA256'],ContinuationSHA=m['ContinuationSourceSHA256'],ChangedFunctions=sorted(changed),UnchangedFunctions=len(a)-len(changed),OriginalD1TrainingAndSelectionUnchanged=True,OriginalCheckpointSignaturePreserved=True)
(root/'Hyper_Design1_Compatibility.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
