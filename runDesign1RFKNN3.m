function runDesign1RFKNN3(classifier,diseaseIndex)
% Run one classifier/disease job, or both classifiers on all six diseases.
root=fileparts(mfilename('fullpath'));
if nargin==0
    for classifier=["RandomForest","KNN3"],runDesign1RFKNN3(classifier,0);end
    return
end
if nargin<2,diseaseIndex=0;end
classifier=string(classifier);
assert(isscalar(classifier)&&ismember(classifier,["RandomForest","KNN3"]),'Select RandomForest or KNN3.');
assert(isscalar(diseaseIndex)&&ismember(diseaseIndex,0:6),'Disease index must be 0 (all) or 1 to 6.');
diseases=["Rekurrensparese","Hyperfunktionelle","Laryngitis", ...
    ("Reinke "+string(char(214))+"dem"),"Spasmodische Dysphonie","Stimmlippenpolyp"];
input=fullfile(root,'datasets','approved-cycle43-v5');
active="";out=fullfile(root,'design1-rf-knn3-results',classifier,'all_diseases');n=6;
if diseaseIndex~=0
    active=diseases(diseaseIndex);
    out=fullfile(root,'design1-rf-knn3-results',classifier,sprintf('disease_%d',diseaseIndex));n=1;
end
if ~isfolder(out),mkdir(out);end
diary(fullfile(out,'Execution_Log.txt'));cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
options=struct('InputDir',input,'OutputDir',out,'Diseases',diseases,'ActiveDisease',active, ...
    'DesignIndices',1,'Classifiers',classifier,'RepeatIndices',1,'PilotMode',true,'NumRepeats',100, ...
    'UseParallel',true,'Resume',true,'QuickTest',false,'Stage',"all",'WarmStartRoot',"",'RunBudgetHours',5);
VoiceDiseaseModeling_Design1_RF_KNN3(options);
status=readtable(fullfile(out,'Run_Status.xlsx'),'TextType','string');disp(status);
assert(height(status)==n&&all(status.Status=="Completed_all"),'Incomplete run; check Run_Status.xlsx and Execution_Log.txt.');
books=dir(fullfile(out,'Repeat_001','*','*_Results.xlsx'));
assert(numel(books)==n,'Expected one disease workbook per disease.');
expected=["S1_25ms";"S2_75ms";"S3A_Hybrid";"S3B_Voting"];
for j=1:numel(books)
    path=fullfile(books(j).folder,books(j).name);
    summary=readtable(path,'Sheet','Summary','TextType','string');
    equal=readtable(path,'Sheet','ComparableCountSummary','TextType','string');
    validateSummary(summary,expected,classifier);
    validateSummary(equal,"Comparable_"+expected,classifier);
end
end

function validateSummary(t,scenarios,classifier)
assert(height(t)==numel(scenarios)&&isequal(sort(t.Scenario),sort(scenarios))&&all(t.Design=="D1_FS"), ...
    'Unexpected design or missing scenario.');
for j=1:height(t)
    assert(all(split(t.Classifier(j)," + ")==classifier),'Unexpected classifier.');
end
required=["CVMeanAccuracy","CVStdAccuracy","CVMeanBalancedAccuracy","CVMeanSensitivity", ...
    "CVMeanSpecificity","CVMeanF1","CVMeanTP","CVMeanTN","CVMeanFP","CVMeanFN", ...
    "TestAccuracy","TestBalancedAccuracy","TestSensitivity","TestSpecificity","TestF1", ...
    "TestTP","TestTN","TestFP","TestFN"];
assert(all(ismember(required,string(t.Properties.VariableNames))),'Missing evaluation columns.');
end
