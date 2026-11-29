function runJointLaryngitisReal
root=fileparts(mfilename('fullpath'));input=fullfile(root,'datasets','approved-cycle43-v5');
manifest=jsondecode(fileread(fullfile(input,'manifest.json')));
for j=1:numel(manifest)
 if contains(string(manifest(j).File),"Healthy")||contains(string(manifest(j).File),"Laryngitis")
  assert(strcmp(localSHA(fullfile(input,manifest(j).File)),manifest(j).PackedSHA256),'Input integrity mismatch.');
 end
end
output=fullfile(root,'joint-laryngitis-real');if ~isfolder(output),mkdir(output);end
options=struct('InputDir',input,'OutputDir',output,'Diseases',"Laryngitis",'ActiveDisease',"Laryngitis", ...
 'RepeatIndices',1,'PilotMode',true,'UseParallel',true,'Resume',true,'QuickTest',false, ...
 'Stage',"all",'WarmStartRoot',"",'RunBudgetHours',5,'AdaptiveFeatureSelection',true, ...
 'IncludeComparableCount',true,'ActiveDesigns',3,'JointMaxPasses',1,'ResumeSourceSHA',"",'ResumeExecutionSHA',"");
source=localSHA(fullfile(root,'VoiceDiseaseModeling_JointWindows_Laryngitis.m'));
writeJSON(fullfile(output,'Invocation.json'),struct('Experiment',"JointWindows_Laryngitis_v1", ...
 'SourceSHA',source,'Disease',"Laryngitis",'JointMaxPasses',1,'QuickTest',false, ...
 'WindowObjective',"Best full-43-feature seven-classifier mean subject CV Accuracy", ...
 'InitialWindowMap',[25*ones(1,10),75*ones(1,33)],'TestPreviouslyInspected',true));
file=fullfile(output,'CaseOutcome.json');if isfile(file),delete(file);end
started=tic;diary(fullfile(output,'Execution_Log.txt'));guard=onCleanup(@()diary('off')); %#ok<NASGU>
VoiceDiseaseModeling_JointWindows_Laryngitis(options);
status=readtable(fullfile(output,'Run_Status.xlsx'),'TextType','string');
complete=height(status)==1&&all(status.Status=="Completed_all");paused=any(status.Status=="PausedBudget");
writeJSON(file,struct('Complete',complete,'PausedBudget',paused,'SourceSHA',source, ...
 'ElapsedSeconds',toc(started),'States',status.Status,'Details',status.Detail));
assert(complete||paused,'Joint-window real experiment failed; inspect LastFailure.mat.');
if complete
 fprintf('JOINT_LARYNGITIS_REAL_COMPLETED\n');
else,fprintf('JOINT_LARYNGITIS_PAUSED_CHECKPOINTS_RETAINED\n');end
end
function writeJSON(file,value)
fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(value)); %#ok<NASGU>
end
function value=localSHA(file)
md=java.security.MessageDigest.getInstance('SHA-256');fid=fopen(file,'rb');assert(fid>=0);guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
while true,bytes=fread(fid,1024*1024,'*uint8');if isempty(bytes),break;end;md.update(typecast(bytes,'int8'));end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
