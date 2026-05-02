% """""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""
% "                      Sample Aligned (All Models)                      "
% """""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""
clearvars -except number_of_iterations ambiguity
clc
clear
close all
% '''''''''''''''''''''''  Please select parpool value ''''''''''''''''''''
% parpool();
% '''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''''
number_of_iterations = 1000;
ambiguity = 28;
start_point = -3.5; %-1; 
end_point = 2.7; %1.6; 
start_prime = -0.2;
end_prime = 1.6;
% =============================================
all_correlations_PFC = load('RSMs_56x56_PFC_windowidth0.1_stepsize0.05.mat', 'correlation_saved');
all_correlations_PFC = all_correlations_PFC.correlation_saved;
all_correlations_IT = load('RSMs_56x56_IT_windowidth0.1_stepsize0.05.mat', 'correlation_saved');
all_correlations_IT = all_correlations_IT.correlation_saved;
num_matrices = length(all_correlations_PFC);
x = linspace(start_point, end_point, num_matrices); 
onset = find(ismembertol(x,start_prime));
endset =  find(ismembertol(x,end_prime));
upper_tri_indices = find(triu(ones(ambiguity*2,ambiguity*2), 1));
% Models:
cat11 = [1,2,3,4,5,6,7];cat21 = cat11+7;dog11 = cat21+7;dog21 = dog11+7;
cat12 = cat11+ambiguity; cat22 = dog11+ambiguity; dog12 = cat21+ambiguity; dog22 = dog21+ambiguity;
Scheme_Model = zeros(ambiguity*2,ambiguity*2);
Scheme_Model(1:ambiguity,1:ambiguity) = 1;
Scheme_Model(ambiguity+1:ambiguity*2,ambiguity+1:ambiguity*2) = 1;
Categories_Model = zeros(ambiguity*2,ambiguity*2);
Categories_Model(1:ambiguity/2,1:ambiguity/2) = 1;
Categories_Model(ambiguity/2+1:ambiguity,ambiguity/2+1:ambiguity) = 1;
Categories_Model(ambiguity+1:ambiguity+ambiguity/2,ambiguity+1:ambiguity+ambiguity/2) = 1;
Categories_Model(ambiguity+ambiguity/2+1:ambiguity*2,ambiguity+ambiguity/2+1:ambiguity*2) = 1;
Irr_categories_Model = zeros(ambiguity*2,ambiguity*2);
Irr_categories_Model([cat11,dog11],[cat11,dog11]) = 1;
Irr_categories_Model([cat21,dog21],[cat21,dog21]) = 1;
Irr_categories_Model([cat12,cat22],[cat12,cat22]) = 1;
Irr_categories_Model([dog12,dog22],[dog12,dog22]) = 1;
Cats_Model = zeros(ambiguity*2,ambiguity*2);
Cats_Model([cat11,cat21,cat12,cat22],[cat11,cat21,cat12,cat22]) = 1;
Dogs_Model = zeros(ambiguity*2,ambiguity*2);
Dogs_Model([dog11,dog21,dog12,dog22],[dog11,dog21,dog12,dog22]) = 1;
Gocs_Model = zeros(ambiguity*2);
Gocs_Model([cat11,dog11,cat12,dog12],[cat11,dog11,cat12,dog12]) = 1;
Tads_Model = zeros(ambiguity*2);
Tads_Model([cat21,dog21,cat22,dog22],[cat21,dog21,cat22,dog22]) = 1;
cats_dogs = Cats_Model+Dogs_Model;
gocs_tads = Gocs_Model+Tads_Model;
% Far Model
Far_Model = zeros(ambiguity*2,ambiguity*2)*NaN;
Far_Model([1,2,5,12,9,8],[1,2,5,12,9,8])=1;
Far_Model([15,17,20,26,23,22],[15,17,20,26,23,22])=1;
Far_Model([1,2,5,12,9,8],[15,17,20,26,23,22])=0;
Far_Model([15,17,20,26,23,22],[1,2,5,12,9,8])=0;
Far_Model([29,31,34,40,37,36],[29,31,34,40,37,36])=1;
Far_Model([43,45,48,55,52,50],[43,45,48,55,52,50])=1;
Far_Model([29,31,34,40,37,36],[43,45,48,55,52,50])=0;
Far_Model([43,45,48,55,52,50],[29,31,34,40,37,36])=0;
% Close Model
Close_Model = zeros(ambiguity*2,ambiguity*2)*NaN;
Close_Model([4,11,6,7,14,13],[11,4,6,7,14,13])=1;
Close_Model([18,25,19,21,28,27],[18,25,19,21,28,27])=1;
Close_Model([4,11,6,7,14,13],[18,25,19,21,28,27])=0;
Close_Model([18,25,19,21,28,27],[4,11,6,7,14,13])=0;
Close_Model([32,39,33,35,42,41],[32,39,33,35,42,41])=1;
Close_Model([46,53,47,49,56,54],[46,53,47,49,56,54])=1;
Close_Model([32,39,33,35,42,41],[46,53,47,49,56,54])=0;
Close_Model([46,53,47,49,56,54],[32,39,33,35,42,41])=0;
% Morph Model
morph_percent = [1 0 0 0; 0.8 0.2 0 0; 0.8 0 0.2 0; 0.8 0 0 0.2; 0.6 0.4 0 0;...
    0.6 0 0.4 0; 0.6 0 0 0.4; 0 1 0 0; 0.2 0.8 0 0; 0 0.8 0 0.2;...
    0 0.8 0.2 0; 0.4 0.6 0 0; 0 0.6 0 0.4; 0 0.6 0.4 0; 0 0 1 0; 0.2 0 0.8 0;...
    0 0 0.8 0.2; 0 0.2 0.8 0; 0.4 0 0.6 0; 0 0 0.6 0.4; 0 0.4 0.6 0;...
    0 0 0 1; 0 0 0.2 0.8; 0 0.2 0 0.8; 0.2 0 0 0.8; 0 0 0.4 0.6; 0 0.4 0 0.6;...
    0.4 0 0 0.6; 1 0 0 0; 0.8 0.2 0 0; 0.8 0 0.2 0; 0.8 0 0 0.2; 0.6 0.4 0 0;...
    0.6 0 0.4 0; 0.6 0 0 0.4; 0 0 1 0; 0.2 0 0.8 0;...
    0 0 0.8 0.2; 0 0.2 0.8 0; 0.4 0 0.6 0; 0 0 0.6 0.4; 0 0.4 0.6 0; 0 1 0 0;...
    0.2 0.8 0 0; 0 0.8 0 0.2; 0 0.8 0.2 0; 0.4 0.6 0 0; 0 0.6 0 0.4; 0 0.6 0.4 0;...
    0 0 0 1; 0 0 0.2 0.8; 0 0.2 0 0.8; 0.2 0 0 0.8; 0 0 0.4 0.6; 0 0.4 0 0.6;...
    0.4 0 0 0.6];
morph_model = corr(morph_percent');
morph_model_normalized = normalize(morph_model,'range',[0 1]);
% Geometry Model
X = [0 1 0 1 2 0 2, 5 4 5 4 3 5 3, 0 0 1 1 0 2 2, 5 4 5 4 3 5 3, ...
    0 1 0 1 2 0 2, 0 0 1 1 0 2 2, 5 4 5 4 3 5 3, 5 4 5 4 3 5 3];
Y = [0 0 1 1 0 2 2, 0 0 1 1 0 2 2, 5 4 5 4 3 5 3, 5 5 4 4 5 3 3, ...
    0 0 1 1 0 2 2, 5 4 5 4 3 5 3, 0 0 1 1 0 2 2, 5 5 4 4 5 3 3];
xy = [X ; Y];
distance = squareform(pdist(xy'));
geometry_model = corr(distance);
geometry_model_normalized = normalize(geometry_model,'range',[0 1]);
% _________________________________________________________________________
% ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
models(:,1) = Categories_Model(upper_tri_indices);
models(:,2) = Irr_categories_Model(upper_tri_indices);
models(:,3) = cats_dogs(upper_tri_indices);
models(:,4) = gocs_tads(upper_tri_indices);
models(:,5) = Far_Model(upper_tri_indices);
models(:,6) = Close_Model(upper_tri_indices);
models(:,7) = morph_model_normalized(upper_tri_indices);
models(:,8) = geometry_model_normalized(upper_tri_indices);
names = string({'Categories','IrrelevantCategories','CatsDogs','GocsTads','Far','Close','Morph','Geometry'});
% _________________________________________________________________________
% ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
% Main analyses
roi_1 = 1; % region 1 index
roi_2 = 2; % region 2 index    
roi1_model_based_Significancy = zeros((num_matrices));
roi2_model_based_Significancy = zeros((num_matrices));
for mdl = 1:size(models,2)
    model = models(:,mdl);
    model_name = names(mdl);
    % setting of Pratial out section
    if model_name == 'Categories' || model_name == 'IrrelevantCategories'
        partial_model = Scheme_Model(upper_tri_indices);
    else
        partial_model = [];
    end
for iter = 1: number_of_iterations+1
    fprintf(" %s  ..Sample On.. >> iteration number: %d \n",model_name,iter)
    if iter == 1
        perm_per_iter = 1:ambiguity*2;
    else
        perm_per_iter = randperm(ambiguity*2);
    end
    % Apply Permutation over RDMs
    for i = 1:num_matrices
        % Extract upper triangular part of the current correlation matrix
        correlation_matrix_PFC = all_correlations_PFC{i}(perm_per_iter,perm_per_iter);
        correlation_matrix_IT = all_correlations_IT{i}(perm_per_iter,perm_per_iter);
        current_matrix_upper_PFC = correlation_matrix_PFC(upper_tri_indices);
        current_matrix_upper_IT = correlation_matrix_IT(upper_tri_indices);
        RDVs(:,i,1) = current_matrix_upper_IT;
        RDVs(:,i,2) = current_matrix_upper_PFC;
    end
    roi1_model_based = zeros((num_matrices));
    roi2_model_based = zeros((num_matrices));
    parfor t_time = onset:endset % present time point
        for  g_time = onset:endset % generalization time point
            roi1_pres = squeeze(RDVs(:, t_time, roi_1));
            roi1_accross_time = squeeze(RDVs(:, g_time, roi_1));
            roi2_pres = squeeze(RDVs(:, t_time, roi_2));
            roi2_accross_time = squeeze(RDVs(:, g_time, roi_2));
            roi1_first(t_time,g_time) = partial_corr_mult(roi1_pres, model, partial_model);
            roi1_second(t_time,g_time) = partial_corr_mult(roi1_pres, model, [roi1_accross_time, partial_model]); 
            roi2_first(t_time,g_time) = partial_corr_mult(roi2_pres, model, partial_model);
            roi2_second(t_time,g_time) = partial_corr_mult(roi2_pres, model, [roi2_accross_time, partial_model]);
            roi1_model_based(t_time,g_time) = partial_corr_mult(roi1_pres, model, partial_model) - ...
                                  partial_corr_mult(roi1_pres, model, [roi1_accross_time, partial_model]);          
            roi2_model_based(t_time,g_time) = partial_corr_mult(roi2_pres, model, partial_model) - ...
                                  partial_corr_mult(roi2_pres, model, [roi2_accross_time, partial_model]);
        end
    end
    if iter == 1
        roi1_model_based_Original = roi1_model_based;
        roi2_model_based_Original = roi2_model_based;
    else
        roi1_model_based_Significancy = (roi1_model_based_Original>roi1_model_based) + roi1_model_based_Significancy;
        roi2_model_based_Significancy = (roi2_model_based_Original>roi2_model_based) + roi2_model_based_Significancy;
    end  
end
T_G_both(:,:,1) = roi1_model_based_Original;T_G_both(:,:,2) = roi2_model_based_Original;
roi1_both(:,:,1) = roi1_first; roi1_both(:,:,2) = roi1_second;
roi2_both(:,:,1) = roi2_first; roi2_both(:,:,2) = roi2_second;
T_G_both_Significancy(:,:,1) = roi1_model_based_Significancy;
T_G_both_Significancy(:,:,2) = roi2_model_based_Significancy;

fprintf('______model:: %s is being done______\n',model_name);
filename1 = strcat('Temporal_Generalization_',model_name,'_100_Perm_Generated.mat');
filename2 = strcat('Temporal_Generalization_Significancy',model_name,'_100.mat');
filename3 = strcat('TG_roi1_both_',model_name,'.mat');
filename4 = strcat('TG_roi2_both_',model_name,'.mat');
save(filename1,"T_G_both")
save(filename2,"T_G_both_Significancy")
save(filename3,"roi1_both")
save(filename4,"roi2_both")
end 

