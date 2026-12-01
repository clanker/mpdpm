cd /Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/rungmms/res_v3
pred = [];
for i = 1:25
   filename = strcat('pred_gmm_FINALcs', num2str(i), '.mat');
   load(filename)
   pred = [pred; predvals];    
end
csvwrite('cs_gmm_pred.csv',pred);
