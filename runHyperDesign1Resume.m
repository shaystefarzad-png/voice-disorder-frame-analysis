function runHyperDesign1Resume
root=fileparts(mfilename('fullpath'));manifest=jsondecode(fileread(fullfile(root,'Hyper_Design1_Continuation_Manifest.json')));
assert(string(localSHA(fullfile(root,'VoiceDiseaseModeling_Design1_HyperResume.m')))==string(manifest.ContinuationSourceSHA256));
input=fullfile(root,'datasets','approved-cycle43-v5');inputs=jsondecode(fileread(fullfile(input,'manifest.json')));
for j=1:numel(inputs),assert(strcmp(localSHA(fullfile(input,inputs(j).File)),inputs(j).PackedSHA256),'Input integrity mismatch.');end
output=fullfile(root,'final-complete-real','disease_2');assert(isfile(fullfile(output,'Study_Protocol.mat')),'Original Hyper checkpoint protocol is required.');
diseases=["Rekurrensparese","Hyperfunktionelle","Laryngitis",("Reinke "+string(char(214))+"dem"),"Spasmodische Dysphonie","Stimmlippenpolyp"];
options=struct('InputDir',input,'OutputDir',output,'Diseases',diseases,'ActiveDisease',"Hyperfunktionelle", ...
 'RepeatIndices',1,'PilotMode',true,'NumRepeats',100,'UseParallel',true,'Resume',true,'QuickTest',false, ...
 'Stage',"all",'WarmStartRoot',"",'RunBudgetHours',5, ...
 'ResumeSourceSHA',string(manifest.ScientificIdentitySourceSHA256),'ResumeExecutionSHA',string(manifest.ContinuationSourceSHA256));
verify=options;verify.Stage="resume_check";VoiceDiseaseModeling_Design1_HyperResume(verify);
caseFile=fullfile(output,'CaseOutcome_D1.json');if isfile(caseFile),delete(caseFile);end
writeJSON(fullfile(output,'Hyper_D1_Invocation.json'),struct('Disease',"Hyperfunktionelle",'Design',"D1_FS", ...
 'ExecutionSourceSHA',string(manifest.ContinuationSourceSHA256),'ScientificIdentitySHA',string(manifest.ScientificIdentitySourceSHA256),'Role',"Original D1 resumed; exploratory after prior Test inspection"));
diary(fullfile(output,'Hyper_D1_Execution_Log.txt'));guard=onCleanup(@()diary('off')); %#ok<NASGU>
started=tic;VoiceDiseaseModeling_Design1_HyperResume(options);
status=readtable(fullfile(output,'Run_Status.xlsx'),'TextType','string');
complete=height(status)==1&&all(status.Status=="Completed_all");paused=any(status.Status=="PausedBudget");
writeJSON(caseFile,struct('Complete',complete,'PausedBudget',paused,'ElapsedSeconds',toc(started), ...
 'SourceSHA',string(manifest.ContinuationSourceSHA256),'Status',status.Status,'Detail',status.Detail));
assert(complete||paused,'Hyper fixed D1 failed; inspect LastFailure.mat.');
if complete
 saved=dir(fullfile(output,'Repeat_001','*','COMPLETE.mat'));assert(numel(saved)==1);
 a=load(fullfile(saved.folder,saved.name),'result');r=a.result;
 assert(height(r.Summary)==4&&all(r.Summary.Design=="D1_FS")&&all(r.Summary.Disease=="Hyperfunktionelle"));
 fprintf('HYPER_FIXED_DESIGN1_COMPLETED\n');
else,fprintf('HYPER_FIXED_DESIGN1_PAUSED_CHECKPOINTS_RETAINED\n');end
end
function writeJSON(file,value)
fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(value)); %#ok<NASGU>
end
function value=localSHA(file)
md=java.security.MessageDigest.getInstance('SHA-256');fid=fopen(file,'rb');assert(fid>=0);guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
while true,bytes=fread(fid,1024*1024,'*uint8');if isempty(bytes),break;end;md.update(typecast(bytes,'int8'));end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
