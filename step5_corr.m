clear
clc

% Compare discovery and validation maps in the same regional order.
regiDir = fullfile(pwd,'Results','Regi');
cd(regiDir)
load PLS_brain_lung.mat % GMV ALFF FCS 
Data = Old;

cd(regiDir)
load PLS_brain_lung_new.mat % GMV ALFF FCS 
New_loading = New;

for i = 1:3
    [r(i,1),~] = corr(Data(:,i),New_loading(:,i),'type','Spearman');    
end

gretna_plot_regression(Data(:,3),New_loading(:,3), 1)

cd(fileparts(fileparts(regiDir)))
