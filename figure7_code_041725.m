%% 7d
clear;close all;clc;
tbl_in = readtable("D:\HoweLabCode\paper_pav2cue_data_git\data_041725\fig7_stats.xlsx",Sheet="7d_dip_amp");
output = "";

for ci=1:2
    data_tbl = [];
    for i=(1:3)+3*(ci-1)
        tmp = tbl_in(:,string(tbl_in.Properties.VariableNames([i,7])));
        tmp = cat(2,tmp,repmat(tbl_in.Properties.VariableNames(i),size(tbl_in,1),1));
        tmp.Properties.VariableNames = ["value","mouse","phase"];
        data_tbl = cat(1,data_tbl,tmp);
    end
    
    lme = fitlme(data_tbl, 'value ~ phase + (1 | mouse)');
    lme_string = evalc('disp(lme)');
    
    [p_post_extinct10,F1] = coefTest(lme, [0,1,0]);
    [p_post_extinct90,F2] = coefTest(lme, [0,0,1]);
    [p_extinct10_extinct90,F3] = coefTest(lme, [0,-1,1]);
    p_adjusted = min([p_post_extinct10,p_post_extinct90,p_extinct10_extinct90]*3,1);
    tmp = sprintf("Bonferroni adjusted p value: post_vs_10%%, post_vs_90%%, 10%%_vs_90%% = %0.5f, %0.5f, %0.5f\n" + ...
        "F value = %0.5f, %0.5f, %0.5f\n\n\n\n\n\n\n\n",p_adjusted,F1,F2,F3);
    output = sprintf("%s------------------------\ncue %d \n------------------------\n%s %s  \n\n\n\n\n",output,ci,tmp,lme_string);
end

fileID = fopen('D:\HoweLabCode\paper_pav2cue_data_git\data_041725\fig7D.txt', 'w');  % 'w' stands for write mode
fprintf(fileID, '%s\n', output);
fclose(fileID);


%% 7j
clear;close all;clc;
tbl_in = readtable("D:\HoweLabCode\paper_pav2cue_data_git\data_041725\fig7_stats.xlsx",Sheet="7j_dip_amp_prepost");
output = "";

data_tbl = [];
for i=1:2
    tmp = tbl_in(:,string(tbl_in.Properties.VariableNames([i,3])));
    tmp = cat(2,tmp,repmat(tbl_in.Properties.VariableNames(i),size(tbl_in,1),1));
    tmp.Properties.VariableNames = ["value","mouse","phase"];
    data_tbl = cat(1,data_tbl,tmp);
end

lme = fitlme(data_tbl, 'value ~ phase + (1 | mouse)');
lme_string = evalc('disp(lme)');

[p_pre_post,F1] = coefTest(lme,[0,1]);
tmp = sprintf("p value: pre_vs_post = %0.5f\n" + ...
        "F value = %0.5f\n\n\n\n\n\n\n\n",p_pre_post,F1);
output = sprintf("%s%s%s  \n\n\n\n\n",output,tmp,lme_string);

fileID = fopen('D:\HoweLabCode\paper_pav2cue_data_git\data_041725\fig7J.txt', 'w');  % 'w' stands for write mode
fprintf(fileID, '%s\n', output);
fclose(fileID);


%% test
clear;close all;clc;
my_data = rand([10,3],"single");
[a,b,c] = kruskalwallis(my_data);