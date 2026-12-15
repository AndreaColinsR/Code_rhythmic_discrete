function Main_reproduce_figures
%% Main_reproduce_figures reproduces the figures of the manuscript
% for this, download a copy of the data from the Mendeley repository.
%
% To create the supplementary videos please uncomment the lines in the
% sections Video 1 and Video 2
%
% By default the following code produces the main figures and supplementary
% figures. To produce the main figures only, please set the variable
% plot_supp_figs.do_plot = 0
% 
%
% This code will create a new folder named "Output_files" to save
% intermediate results
%
%
% 04/09/2025
% Andrea Colins Rodriguez
%
% 17/08/2026
% Scripts were updated to reproduce new supplementary figures
%
% 15/12/2026
% Scripts were updated to add model whose inputs are rotated



tic
%% Toolboxes
jPCA_path='C:\Users\andre\OneDrive - Universidad Adolfo Ibanez\Office computer\codes_from_papers\jPCA_ForDistribution';
dPCA_path='C:\Users\andre\OneDrive - Universidad Adolfo Ibanez\Office computer\codes_from_papers\kobak2016';
dataset_path = 'C:\Users\andre\OneDrive - Universidad Adolfo Ibanez\Office computer\Dynamical_systems_Cortex\Data_Russo';

addpath('.\Functions')

%% add necessary toolboxes - not necessary for code review
addpath(genpath(jPCA_path))
addpath(genpath(dPCA_path))

% Plot supplementary figures?
plot_supp_figs.do_plot = 1; % 1 = Yes, 0 = No.

%% 0. Define PCA trajectories and save results in Output_files folder
mkdir Output_files
create_all_output_files(dataset_path)

    
if plot_supp_figs.do_plot == 1
    % if plotting supplemetary figures, then create all the necessary
    % figures
    plot_supp_figs.Ouputs = {figure,figure};
    plot_supp_figs.LDS = figure;
    plot_supp_figs.Prep_M1 = figure;
    plot_supp_figs.dPCA_M1 = figure;
    plot_supp_figs.TC = figure; % temporal context
    plot_supp_figs.Prep_SMA = figure;
    plot_supp_figs.dPCA_SMA = figure;
end
%% Figure 1
animal = 'Drake';
Plot_kinematics(animal,dataset_path)
test_raster_different_N_cycles(animal)



%% Train neural networks here
% Uncomment the following line to create inputs of the different models
% Create_Inputs_RNN

% Training of RNNs is performed in Python. Please see Jupyter Notebooks.
% The rest of the code assumes that networks are already trained


%% Figure 2
region_name='M1';
output_region='EMG';
hypotheses={'same','different'};
figM1=figure;
%% Analyse neural recordings
testing_Cortical_Data_as_RNN(region_name,figM1,plot_supp_figs)
compare_network_families(region_name,output_region,hypotheses,figM1,plot_supp_figs)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Video 1
% RNN_name_same = 'Scores_Trained_EMG_same_Drake_14';
% RNN_name_diff = 'Scores_Trained_EMG_different_Drake_12';
% i_dir = 2;
% i_pos = 1;
% play_video_rhythmic_discrete(region_name,animal,RNN_name_same,RNN_name_diff,i_dir,i_pos)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Figure 3
region_name='SMA';
output_region='M1';
hypotheses={'same','different'};
figSMA=figure;

testing_Cortical_Data_as_RNN(region_name,figSMA,plot_supp_figs)
compare_network_families(region_name,output_region,hypotheses,figSMA,plot_supp_figs)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Video 2
% animal = 'Cousteau';
% RNN_name_same = 'Scores_Trained_M1_same_Cousteau_1';
% RNN_name_diff = 'Scores_Trained_M1_different_Cousteau_10';
% i_dir = 2;
% i_pos = 1;
% play_video_rhythmic_discrete(region_name,animal,RNN_name_same,RNN_name_diff,i_dir,i_pos)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Figure 4 
rotate_different_control=true;
figure_rotate=figure;

if plot_supp_figs.do_plot == 1
    % if plotting supplemetary figures, then create all the necessary
    plot_supp_figs2.do_plot = 1;
    % figures
    plot_supp_figs2.Ouputs = {[],[]};
    plot_supp_figs2.LDS = [];
    plot_supp_figs2.Prep_SMA = [];
    plot_supp_figs2.dPCA_SMA = figure;
else
    plot_supp_figs2.do_plot = 0;
end

%% adding angles of rotation plot by hand.
%% the function that performs the rotation of the input can be found in rotate_input_SMA
figure(figure_rotate)
subplot(4,4,1)
hold on
ncycle=[0.5 1 2 4 7];
alpha=(pi/2-(pi/2)./(1+exp(4-2*[0.5 1 2 4 7])))*180/pi;
woRotation= [90 90 0 0 0];
plot(ncycle,alpha,'r')
plot(ncycle,woRotation,'Color',[0.5 0.5 0.5])
legend('Rotated','Original')
box off
hypotheses={'different'};
% uncomment the following line for direct comparison of model with neural
% data
%testing_Cortical_Data_as_RNN(region_name,figure_rotate,plot_supp_figs2)
compare_network_families(region_name,output_region,hypotheses,figure_rotate,plot_supp_figs2,rotate_different_control)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Supplementary figure different inputs
if plot_supp_figs.do_plot == 1

    figure(plot_supp_figs.TC)
    Supplementary_temporal_context

    %%%%%%%%%%%%%%%%%%%%%%%%% Supp figure 3
    Angle_mov_type_unbiasedRNN

    %%%%%%%%%%%%%%%%%%%%%%%%% Supp figure 6
    Supplementary_variants_models_M1_different_controls

    %%%%%%%%%%%%%%%%%%%%%%%%% Supp figure 7
    plot_supp_figs2.do_plot = 0; % 1 = Yes, 0 = No.
    region_name='SMA';
    output_region='EMG';
    hypotheses={'EMG_same','EMG_different'};
    figSMA2=figure;
    compare_network_families(region_name,output_region,hypotheses,figSMA2,plot_supp_figs2)
    

    %%%%%%%%%%%%%%%%%%%%%%%%% Supp figure 10
    %Supplementary_variants_models_SMA_same_controls

    % plot_supp_figs3.do_plot = 0; % 1 = Yes, 0 = No.
    % region_name='SMA';
    % output_region='M1';
    % hypotheses={'same_variant_height'};
    % figSMA3=figure;
    % compare_network_families(region_name,output_region,hypotheses,figSMA3,plot_supp_figs3)
    % 
    % plot_supp_figs4.do_plot = 0; % 1 = Yes, 0 = No.
    % region_name='SMA';
    % output_region='M1';
    % hypotheses={'same_variant_slope'};
    % figSMA4=figure;
    % compare_network_families(region_name,output_region,hypotheses,figSMA4,plot_supp_figs4)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



end
toc
end