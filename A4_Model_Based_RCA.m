% RCA analysis Mastered + Permutation
% Permutation of RDMs for 1000 times is conducted.
% in each iteration RCA over delays is calculated
% logical comparison for finding significant areas of resulting information
% flows is calculated.
clc
clear
close all
ambiguity = 28;
number_of_iterations = 1000;
% """""""""""""""""""""""  Please select parpool value """"""""""""""""""""
% parpool();
% """""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""
nb_of_delays = 30;
start_point = -3.5;
end_point = 2.7;
start_prime = -0.2;
all_correlations_PFC = load('RSMs_56x56_PFC_windowidth0.1_stepsize0.05.mat', 'correlation_saved');
all_correlations_PFC = all_correlations_PFC.correlation_saved;
all_correlations_IT = load('RSMs_56x56_IT_windowidth0.1_stepsize0.05.mat', 'correlation_saved');
all_correlations_IT = all_correlations_IT.correlation_saved;

upper_tri_indices = find(triu(ones(ambiguity*2,ambiguity*2), 1));
num_matrices = length(all_correlations_PFC);
x = linspace(start_point, end_point, num_matrices); 
onset = find(ismembertol(x,start_prime));
onset = onset - (nb_of_delays+1);
% _________________________________________________________________________
% ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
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
delays = [1:1:nb_of_delays]; 
avg_wind = 1; 
RCA_FF_Significancy = zeros(size(delays,2),num_matrices);
RCA_FB_Significancy = zeros(size(delays,2),num_matrices);
for mdl = 1:size(models,2)
    model = models(:,mdl);
    model_name = names(mdl);
    
for iter = 1: number_of_iterations+1
    fprintf(' %s >> iteration number: %d\n',model_name,iter)
    if iter ==1
        perm_per_iter = 1:ambiguity*2;
    else
        perm_per_iter = randperm(ambiguity*2);
    end
    for i = 1:num_matrices
        % Extract upper triangular part of the current correlation matrix
        correlation_matrix_PFC = all_correlations_PFC{i}(perm_per_iter,perm_per_iter);
        correlation_matrix_IT = all_correlations_IT{i}(perm_per_iter,perm_per_iter);
        current_matrix_upper_PFC = correlation_matrix_PFC(upper_tri_indices);
        current_matrix_upper_IT = correlation_matrix_IT(upper_tri_indices);
        RDVs(:,i,1) = current_matrix_upper_IT;% IT is considered as back area/source
        RDVs(:,i,2) = current_matrix_upper_PFC;% PFC is front/destination region
    end
    parfor delay = delays
        roi1_roi2_model_based_new = zeros(size(RDVs, 2), 1);  
        roi2_roi1_model_based_new = zeros(size(RDVs, 2), 1);
                
        for t = (onset + delay ):size(RDVs, 2)% from 0 to 830 windows
            roi1_pres = squeeze(RDVs(:, t, roi_1));
            roi1_past = squeeze(RDVs(:, (t - delay), roi_1));
            roi2_pres = squeeze(RDVs(:, t, roi_2));
            roi2_past = squeeze(RDVs(:, (t - delay), roi_2)); 
            if mdl == 1 || mdl == 2 % Relevant Categories and Irrelevant Categories PartialCorr
                roi1_roi2_model_based_new(t) = partial_corr_mult(model, roi2_pres, [roi2_past, partialization_model]) - ...
                                          partial_corr_mult(model, roi2_pres, [roi2_past, roi1_past, partialization_model]);         
                roi2_roi1_model_based_new(t) = partial_corr_mult(model, roi1_pres, [roi1_past, partialization_model]) - ...
                                          partial_corr_mult(model, roi1_pres, [roi1_past, roi2_past, partialization_model]);
            else
            roi1_roi2_model_based_new(t) = partial_corr_mult(model, roi2_pres, [roi2_past, []]) - ...
                                          partial_corr_mult(model, roi2_pres, [roi2_past, roi1_past, []]);         
            roi2_roi1_model_based_new(t) = partial_corr_mult(model, roi1_pres, [roi1_past, []]) - ...
                                          partial_corr_mult(model, roi1_pres, [roi1_past, roi2_past, []]);
            end
        end
        RCA_FF(delay,:) = roi1_roi2_model_based_new;
        RCA_FB(delay,:) = roi2_roi1_model_based_new;
        if iter == 1
            % 7 and 8 columns are bc of other codes using this result.
            RCA_all_saved{delay}(:,1) = roi1_roi2_model_based_new;
            RCA_all_saved{delay}(:,2) = roi2_roi1_model_based_new;
        end
    end
    if iter == 1
        RCA_FF_Original = RCA_FF;
        RCA_FB_Original = RCA_FB;
    else
        RCA_FF_Significancy = (RCA_FF_Original > RCA_FF) + RCA_FF_Significancy;
        RCA_FB_Significancy = (RCA_FB_Original > RCA_FB) + RCA_FB_Significancy;
    end
end
RCA_FFandFB_Significancy{1}(:,:) = RCA_FF_Significancy; RCA_FFandFB_Significancy{2}(:,:) = RCA_FB_Significancy;

fprintf('___RCA analysis for model:: %s is being done___\n',model_name);
filename1 = strcat('RCA_',model_name,'_saved_100_Perm_Generated.mat');
filename2 = strcat('RCA_FFandFB_Significancy_',model_name,'_100.mat');

save(filename1,"RCA_all_saved")
save(filename2,"RCA_FFandFB_Significancy")
end







% Partial correlation function
function r = partial_corr_mult(x, y, z)
    % Ensure that x and y are column vectors
    x = x(:);
    y = y(:);
    
    % If z is empty, perform a simple correlation
    if isempty(z)
        r = corr(x, y,'rows','pairwise');
        return;
    end
    
    % Otherwise, perform partial correlation
    if isvector(z)
        z = z(:);
    end
    
    % Regress x on z
    reg_x = fitlm(z, x);
    residuals_x = x - predict(reg_x, z);
    
    % Regress y on z
    reg_y = fitlm(z, y);
    residuals_y = y - predict(reg_y, z);
    
    % Compute the correlation between the residuals
    r = corr(residuals_x, residuals_y,'rows','pairwise');
end



