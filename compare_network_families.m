function compare_network_families(region_name,output_region,hypotheses,figW,plot_supp_figs,varargin)
% COMPARE_NETWORK_FAMILIES  Simulates and analises the trained RNNs under 
% each control hypothesis (Same-control RNN family, Different-control RNN family) and plots
% necessary figures of the paper. This functions requires that the RNNs are
% trained and that cortical analyses were already performed by the
% testing_Cortical_Data_as_RNN function. 
%
%
%   COMPARE_NETWORK_FAMILIES(region_name,figW,plot_supp_figs)
%
%   INPUTS
%   ------
%   region_name     : Character array
%                     Name of the cortical region to be analysed ('M1' or 'SMA')
%
%   figW            : Figure handle 
%                     Name of figure where plots will be placed
%
%   plot_supp_figs  : Structure with the information regarding
%   supplementary figures. 
%                   Fields:
%
%                     do_plot   : Scalar (logical or numeric, 0 or 1)
%                                 Flag indicating whether supplementary
%                                 figures should be generated.
%                                 1 = generate supplementary plots
%                                 0 = skip all supplementary plots
%
%                     Prep_M1   : Figure handle
%                                 Figure used for supplementary
%                                 preparation-period plots in M1.
%
%                     Prep_SMA  : Figure handle
%                                 Figure used for supplementary
%                                 preparation-period plots in SMA.
%
%                     dPCA_M1   : Figure handle
%                                 Figure used for supplementary dPCA
%                                 analyses in M1.
%
%                     dPCA_SMA  : Figure handle
%                                 Figure used for supplementary dPCA
%                                 analyses in SMA.
%
%                     LDS       : Figure handle
%                                 Figure used for supplementary Linear
%                                 Dynamical System (LDS) analyses.
%
%
%   OUTPUT
%   ------
%   Plots of example neural trajectories and summary statistics of
%   predictions of cortical activity
%
% Andrea Colins Rodriguez
% 19/12/2025


%% check if user wants to rotate input of different-control RNNs
if numel(varargin)<1

    rotate=false;
else
    rotate=varargin{1};
end

animal = {'Cousteau','Drake'};
Nanimals=length(animal);
%% Extract results from Cortical recordings
results = get_neural_trajectories_info(region_name,output_region,animal);




%% Extract results from RNNs 
plot_supp = plot_supp_figs.do_plot;
Nhyps=length(hypotheses);

ff=dir(['.\Output_files\TrainedRNNs\' region_name '_' hypotheses{1} '\*' hypotheses{1} '_' animal{1} '*']);
NNets = length(ff); %% Trained Networks per hypothesis
Nnets = NNets*Nanimals; %% total number of RNNs (NNnets*2 animals)
corr_CC = nan(Nnets*Nhyps,4);
idx_family=corr_CC;
Angle_rotRNN=nan(NNets*Nanimals,Nhyps);
MinDist=nan(NNets*Nanimals,2,Nhyps);
Dist_prep_onset=nan(NNets*Nanimals,2);

my_dir=pwd;

for i_hyp=1:Nhyps
    
    folder=['.\Output_files\TrainedRNNs\' region_name '_' hypotheses{i_hyp}];

    cd(folder)


   [corr_CC(((i_hyp-1)*Nnets+1:i_hyp*Nnets),:),Angle_rotRNN(:,i_hyp),MinDist(:,:,i_hyp),Dist_prep_onset(:,i_hyp)] = Evaluating_family_of_RNNs(hypotheses{i_hyp},region_name,my_dir,plot_supp_figs,figW,i_hyp,rotate);
   idx_family(((i_hyp-1)*Nnets+1:i_hyp*Nnets))=i_hyp;

    cd(my_dir)
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot results 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


figure(figW)
if ~rotate
subplot(4,4,4)
hold on
plot(0, mean(results.rEMG),'.-','Color',[0 1 1])
ylabel('CCA EMG')
xlim([-0.5 2.5])
xticks(0:3)
ylim([0 1.1])
xticklabels({'Between animals','Same-control','Different-control'})

[~,pval_CCA_EMG_families_test]=ttest2(corr_CC(1:Nnets,4),corr_CC(Nnets+1:end,4));
Nbetter_test = bootstrap(corr_CC(1:Nnets,4),corr_CC(Nnets+1:end,4));

% this measures the percentage of times that model of same control RNNs are
% better than different control RNNs

text(0,0.9,num2str(pval_CCA_EMG_families_test,'%.2e'),'Units','normalized')
text(0,0.8,['B test ' num2str(Nbetter_test,'%.2e') ],'Units','normalized')

[~,pval_CCA_EMG_families_train]=ttest2(corr_CC(1:Nnets,3),corr_CC(Nnets+1:end,3));
Nbetter_train = bootstrap(corr_CC(1:Nnets,3),corr_CC(Nnets+1:end,3));
text(0,0.5,num2str(pval_CCA_EMG_families_train,'%.2e'),'Units','normalized')
text(0,0.4,[ 'B train ' num2str(Nbetter_train,'%.2e')],'Units','normalized')

subplot(4,4,8)
hold on
plot(0, mean(results.r),'.k')
ylabel('CC Internal dynamics')
xlabel('Family type')
ylim([0.2 0.8])
xticks(0:4)
ylim([0 1.1])
xticklabels({'Between animals','Same-control','Different-control'})
xlim([-0.5 5.5])
box off

%% t-test for internal dynamics
[~,pval_CCA_families]=ttest2(corr_CC(1:Nnets,1),corr_CC(Nnets+1:end,1));
text(0,0.9,num2str(pval_CCA_families,'%.2e'),'Units','normalized')
Nbetter_CCA_internal = bootstrap(corr_CC(1:Nnets,1),corr_CC(Nnets+1:end,1));
text(0,0.8,['B CCA ' num2str(Nbetter_CCA_internal,'%.2e')],'Units','normalized')

subplot(4,4,16)
hold on
plot(0, results.Dist_all(:,1),'.k')
plot_fancy_errorbars(1,Dist_prep_onset(:,1),[1 0 0])
plot_fancy_errorbars(2,Dist_prep_onset(:,2),[0 1 0])
xlim([-0.5 2.5])
xticks(0:2)
xticklabels({region_name,'Same-control','Different-control'})
ylim([-0.1 1])

difference_mean_same = abs(mean(mean(results.Dist_all(:,1))-Dist_prep_onset(:,1),'omitnan'));
difference_mean_different = abs(mean(mean(results.Dist_all(:,1))-Dist_prep_onset(:,2),'omitnan'));
disp(['Difference in mean distance between trajectories of rhythmic and discrete (' region_name ', same) = ' num2str(difference_mean_same)])
disp(['Difference in mean distance trajectories of rhythmic and discrete (' region_name ', different) = ' num2str(difference_mean_different)])
end

%% supplementary figures
if plot_supp && strcmp(region_name,'M1')
    figure(plot_supp_figs.LDS)
    subplot(2,4,8)
    hold on
    plot(0, results.Angle_exec,'.k')
    plot([0 4],[90 90],'Color',[0.5 0.5 0.5])
    xlim([-.5 2.5])
    ylim([-10 120])
    ylabel('Angle rot discrete vs rot')
    xticks(0:4)
    xticklabels({region_name,'Same-control','Different-control'})
    box off

    figure(figW)
end

if strcmp(region_name,'M1')
    M1Dist05=results.MinDist_all(:,1);
    subplot(4,4,12)
    hold on
    plot_fancy_errorbars(0,M1Dist05,'k')
    plot_fancy_errorbars(1,MinDist(:,1,1),'r')
    plot_fancy_errorbars(2,MinDist(:,1,2),'g')



    %plot_fancy_errorbars(1,MinDist(:,2,1),colour_dist(2,:))
    %plot_fancy_errorbars(2,MinDist(:,2,2),colour_dist(2,:))
    M1Dist1=results.MinDist_all(:,2);
    %plot(0,M1Dist1,'.','Color',colour_dist(2,:))

    xticks(0:2)
    xticklabels({'M1','Same-control','Different-control'})
    xlim([-0.5 2.5])


    %% statistics
    % is there a difference between networks families?
    [~,pvalDist05]=ttest2(MinDist(:,1,1),MinDist(:,1,2));

    disp(['P value distance to attractor N cycle 0.5 = ' num2str(pvalDist05)])

    [~,pvalDist1]=ttest2(MinDist(:,2,1),MinDist(:,2,2));
    disp(['P value distance to attractor N cycle 1 = ' num2str(pvalDist1)])

    % is there a difference between M1 and the RNNs?
    % same
    [~,pvalDist05M1_same]=ttest2(MinDist(:,1,1),M1Dist05);
    % different
    [~,pvalDist05M1_different]=ttest2(MinDist(:,1,2),M1Dist05);

    disp(['P value distance to attractor M1-RNN_same N cycle 0.5 = ' num2str(pvalDist05M1_same)])
    disp(['P value distance to attractor M1-RNN_different N cycle 0.5 = ' num2str(pvalDist05M1_different)])

    %% same for 1 cycle

    [~,pvalDist1M1_same]=ttest2(MinDist(:,2,1),M1Dist1);
    [~,pvalDist1M1_different]=ttest2(MinDist(:,2,2),M1Dist1);

    disp(['P value distance to attractor M1-RNN_same N cycle 1 = ' num2str(pvalDist1M1_same)])
    disp(['P value distance to attractor M1-RNN_different N cycle 1 = ' num2str(pvalDist1M1_different)])

    subplot(4,4,9)
    hold on
    plot([-1000 4000],[mean(results.Mean_over_time) mean(results.Mean_over_time)],'Color',[0.5 0.5 0.5])

    subplot(4,4,10)
    hold on
    plot([-1000 4000],[mean(results.Mean_over_time) mean(results.Mean_over_time)],'Color',[0.5 0.5 0.5])


end
end

function results=get_neural_trajectories_info(region_name,output_region,animal)

load(['.\Output_files\scores_' animal{1} '_'  region_name '.mat'],'scores','idx_dir','idx_pos','idx_dist','Angle_disc_rhythm','Per_prep','Init_cond_t','MinDist','Dist_all')
scores1=scores;
cond_idx1=[idx_dir,idx_pos,idx_dist];
Angle_exec1=Angle_disc_rhythm;
Per_prep1=Per_prep;
Init_cond_t1=Init_cond_t; %% Add this to the plot
MinDist1=MinDist;
Dist_all1=Dist_all(end,:);
clear scores

load(['.\Output_files\scores_' animal{1} '_'  output_region '.mat'],'scores')
scores_EMG1=scores;
clear scores idx_dir idx_pos idx_dist Angle_rot_cycles Angle_disc_rhythm

load(['.\Output_files\scores_' animal{2} '_'  region_name '.mat'],'scores','idx_dir','idx_pos','idx_dist','Angle_disc_rhythm','Per_prep','MinDist','Mean_over_time','Dist_all')
scores2=scores;
cond_idx2=[idx_dir,idx_pos,idx_dist];
Angle_exec2=Angle_disc_rhythm;
Per_prep2=Per_prep;
Init_cond_t2=Init_cond_t;
Mean_over_time1=Mean_over_time;
MinDist2=MinDist;
Dist_all2=Dist_all(end,:);
clear scores

results.MinDist_all=[MinDist1;MinDist2];

load(['.\Output_files\scores_' animal{2} '_'  output_region '.mat'],'scores')
scores_EMG2=scores;
clear scores

results.r=CCA_RNN_M1(scores1,cond_idx1,scores2,cond_idx2);
results.rEMG=CCA_RNN_M1(scores_EMG1(:,1:4),cond_idx1,scores_EMG2(:,1:4),cond_idx2);
results.Per_prep=[Per_prep1', Per_prep2'];
results.Init_cond=[Init_cond_t1;Init_cond_t2];
results.Angle_exec=[Angle_exec1 Angle_exec2];
Mean_over_time2=Mean_over_time;
results.Mean_over_time=mean([Mean_over_time1(1) Mean_over_time2(1)]);
results.Dist_all=[Dist_all1;Dist_all2];
end