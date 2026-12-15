function [corr_CC,Angle_rotRNN,MinDist,Dist_prep_onset]=Evaluating_family_of_RNNs(hyp,region_name,my_dir,plot_supp_figs,varargin)

if nargin==7
    rotate=varargin{3};
    ifamily=varargin{2};
    figW=varargin{1};
elseif nargin==6
    rotate=false;
    ifamily=varargin{2};
    figW=varargin{1};
elseif nargin==5
    rotate=false;
    ifamily=1;
    figW=varargin{1};
else
    rotate=false;
    figW=figure;
    ifamily=1;
end

if strcmp(hyp,'different')
    ifamily=2;
end

plot_supp = plot_supp_figs.do_plot;

hold on

ff=dir(['.\*' hyp '_Cousteau' '*']);


Nnets=length(ff);
animal = {'Cousteau','Drake'}; % 'E' or 'F'
Nanimal=numel(animal);

SuccesfulNets=zeros(Nanimal,1);
corr_CC=nan(Nnets*Nanimal,4);
R2=nan(Nnets*Nanimal,2);
Angle_rot = nan(Nnets,2);
Angle_disc_rhyth = nan(Nnets,2);
MinDist=nan(Nnets*Nanimal,2);
Init_cond_t = nan(Nnets*Nanimal*4,5);
Nel=600;
Dist2Att_all=nan(Nel,Nnets*Nanimal,5);
Dist_all_prep=nan(100,3,Nnets*Nanimal);
Var_dPCA=nan(Nnets*Nanimal,1); 


%% figures format
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
colour_dist=plasma(5);
if ifamily==1
    colour_animal=[[1 0 0];[1 0.5 0.5]];

elseif ifamily==2
    colour_animal=[[0 1 0];[0.5 1 0.5]];
end


%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Evaluate each animal recording
for i_animal=1:Nanimal
    load([ my_dir '\Output_files\scores_' animal{i_animal} '_'  region_name '.mat'],'scores','idx_dir','idx_pos','idx_dist')

    cond_idx_M1=[idx_dir,idx_pos,idx_dist];

    Results = Evaluate_this_animal(animal{i_animal},hyp,figW,ifamily,scores,cond_idx_M1,region_name,plot_supp_figs,rotate);

    Angle_rot(:,i_animal)=Results.Angle_rot;
    Angle_disc_rhyth(:,i_animal)=Results.Angle_disc_rhyth;
    SuccesfulNets(i_animal)=Results.SuccesfulNets;
    corr_CC((i_animal-1)*Nnets+1:i_animal*Nnets,:)=Results.corr_CC;
    Percentage_all_prep((i_animal-1)*Nnets+1:i_animal*Nnets,:)=Results.Percentage_all_prep;
    Init_cond_t((i_animal-1)*Nnets*4+1:i_animal*Nnets*4,:)=Results.Init_cond_t;
    Dist2Att_all(1:size(Results.Dist2Att_all,1),(i_animal-1)*Nnets+1:i_animal*Nnets,:)=Results.Dist2Att_all;
    Dist_all_prep(:,:,(i_animal-1)*Nnets+1:i_animal*Nnets)=Results.Dist_all_prep;
    R2((i_animal-1)*Nnets+1:i_animal*Nnets,:)=Results.R2;
    Var_dPCA((i_animal-1)*Nnets+1:i_animal*Nnets,:)=Results.Var_dPCA;

end

Angle_rotRNN=Angle_rot(:);

figure(figW)

%% CCA Output RNN vs Output cortical region (e.g EMG vs output of RNN corresponding to M1)
subplot(4,4,4)
hold on
plot_fancy_errorbars(ifamily-0.2,corr_CC(:,3),colour_animal(1,:)) % train 
plot_fancy_errorbars(ifamily+0.2,corr_CC(:,4),colour_animal(1,:))% test


%% successful nets
% subplot(5,4,8)
% hold on
% plot(ifamily,sum(SuccesfulNets),'.','Color',colour_animal(1,:))

%% CCA RNN Internal dynamics vs cortical region dynamics (e.g M1 vs RNN corresponding to M1)
subplot(4,4,8)
hold on
plot_fancy_errorbars(ifamily,corr_CC(:,1),colour_animal(1,:)) % main number
plot_fancy_errorbars(3,corr_CC(:,2),[0 0 0]) %shuffle test

[~,pval_shuffle]=ttest2(corr_CC(:,1),corr_CC(:,2));
Nbetter_CCA_shuffle = bootstrap(corr_CC(:,1),corr_CC(:,2));

text(0.8,1-ifamily*0.1,num2str(pval_shuffle,'%.2e'),'Units','normalized')
text(0.8-ifamily*0.1,1-ifamily*0.2,['B test shuffle' num2str(Nbetter_CCA_shuffle,'%.2e')],'Units','normalized')
%plot_fancy_errorbars(ifamily+0.5,R2(:,2),colour_animal(1,:))

%corr_CC=corr_CC(:,1:end-3);

disp(['Variance explained by 15 top dPCs in ' region_name ' = ' num2str(round(mean(Var_dPCA,'omitnan'))) ' %'])


%% distaces between trajectories (prep)
Dist_prep_onset=squeeze(Dist_all_prep(end,1,:));

subplot(4,4,12+ifamily)
t=fliplr((1:size(Dist_all_prep,1))*-10);
hold on
plot_std(t,mean(Dist_all_prep(:,1,:),3,'omitnan'),std(Dist_all_prep(:,1,:),[],3,'omitnan'),[0.1 0.1 0.1])%% N cycle
plot_std(t,mean(Dist_all_prep(:,2,:),3,'omitnan'),std(Dist_all_prep(:,2,:),[],3,'omitnan'),[0.5 0.6 0.9])%% dir
plot_std(t,mean(Dist_all_prep(:,3,:),3,'omitnan'),std(Dist_all_prep(:,3,:),[],3,'omitnan'),[0.5 0.5 0.5])%% pos
ylim([-0.1 1.2])

if plot_supp

    %% Angle between rotations in discrete and rhythmic
    if strcmp(region_name,'M1')
        figure(plot_supp_figs.LDS)
        subplot(2,4,8)
        hold on
        plot_fancy_errorbars(ifamily,Angle_disc_rhyth(:),colour_animal(1,:))

    end

    % var explained all pars
    if strcmp(region_name,'M1')
        figure(plot_supp_figs.dPCA_M1)
    else
        figure(plot_supp_figs.dPCA_SMA)
    end

    subplot(5,4,16+ifamily)
    hold on
    errorbar(1:4,mean(Percentage_all_prep,'omitnan'),std(Percentage_all_prep,[],'omitnan'),'.-','Color',colour_animal(1,:))
    xticks(1:4)
    xticklabels({'N cycle','Direction','Pos','CI'})
    figure(figW)
end


if strcmp(region_name,'SMA')

    %% SMA plots
    subplot(4,4,12)
    hold on
    plot([0 1],[3-ifamily 3-ifamily],'Color',[0.5 0.5 0.5],'LineWidth',2)
    x= mean(Init_cond_t,'omitnan');
    for i=1:5
        plot(x(i),3-ifamily,'.','MarkerSize',24,'Color',colour_dist(i,:))
    end
    %errorbar(mean(Init_cond_t,'omitnan'),[0.5 1 2 4 7],std(Init_cond_t,'omitnan'),'.-','horizontal','Color',colour_animal(1,:))
    
    xlim([0 1])
    %yticks([0.5 1 2 4 7])
    %ylabel('Number of cycles')
    xlabel('Position trajectory at mov onset')
    xlim([-0.1 1])

else
    %% M1 plots

    % distace to the attractor
    subplot(4,4,8+ifamily)
    hold on
    t2=(0:Nel-1)*10-1000;
    for i_dist=1:5
        plot(t2,mean(Dist2Att_all(:,:,i_dist),2,'omitnan'),'Color',colour_dist(i_dist,:))
    end
    tmpminD=min(Dist2Att_all(:,:,1:2));
    MinDist= squeeze(tmpminD);
end
end



function Results = Evaluate_this_animal(animal,hyp,figW,ifamily,scores_M1,cond_idx_M1,region_name,plot_supp_figs,rotate)
dists=[0.5 1 2 4 7];

Nel=600;
start=1;
ndims=4;

%% i need to rename all files of unbiased hyp according to the other format
ff=dir(['.\*' hyp '_' animal '*']);


Nnetworks=20;

figure(figW)

if contains(hyp,'different')
    load(['.\..\..\RNNs_Inputs\M1_' animal '_different.mat'],'exec','idx_current_cycle')
    training=[0,1,2,3,16,17,18,19]+1;
    test = 5:16 ;
    plot_column  = 2;

else
    load(['.\..\..\RNNs_Inputs\M1_' animal '_same.mat'],'exec','idx_current_cycle')
    training = 13:20;
    test = 1:12;
    plot_column = 1;

end




exec=[exec(training,:);exec(test,:)];
idx_current_cycle=[idx_current_cycle(training,:);idx_current_cycle(test,:)];
Dist_all_prep=nan(100,3,Nnetworks);
Percentage_all_prep=nan(Nnetworks,4);
R2=nan(Nnetworks,2);

corr_CC_internal=nan(Nnetworks,1);
corr_CC_control=nan(Nnetworks,1);
CC_EMG=nan(Nnetworks,2);
Angle_rot=nan(Nnetworks,1);
Angle_disc_rhyth=nan(Nnetworks,1);
Init_cond_t=nan(Nnetworks*4,5);
Dist2Att_all=nan(Nel,Nnetworks,numel(dists));

plot_supp = plot_supp_figs.do_plot;

if plot_supp_figs.do_plot == 1
    if strcmp(region_name,'M1')
        prep_fig = plot_supp_figs.Prep_M1;
        dpca_fig = plot_supp_figs.dPCA_M1;
    else
        prep_fig = plot_supp_figs.Prep_SMA;
        dpca_fig = plot_supp_figs.dPCA_SMA;
    end
else
    prep_fig = [];
    dpca_fig = [];
    plot_supp_figs.LDS = [];
end

Var_dPCA=nan(Nnetworks,1);

for iNet=1:Nnetworks
    if iNet==1  && plot_supp && strcmp(animal,'Cousteau') && strcmp(region_name,'M1')
        figure(plot_supp_figs.Ouputs{ifamily})
        do_plot_output=1;
    else
        do_plot_output=0;
    end

    % load information of the trained RNN
    info = load_RNN_info(ff(iNet).name);
    % Evaluate the trained RNN
    [scores,trials_idx,R2(iNet,:),states,Output_edited,Output_RNN] = Eval_RNN_all_conditions(info.Input,info.Output,info.Test_input,info.Test_Outputs,info.net_params,exec,info.idx_conditions_train,info.idx_conditions_test,do_plot_output,rotate);
   
    % post process only if succesful
    if R2(iNet,2)>=0.8

        [idx_dir,idx_pos,idx_Ncycle,idx_dist,exec2]=find_idx_conds(trials_idx,info.idx_conds_all,idx_current_cycle);

        %% LDS
        if strcmp(region_name,'M1') && plot_supp
            [epochs_all(:,:,iNet),t_end]=LDS_RNN(states,idx_dir,idx_pos,idx_dist);
        end

        %% CCA

        %% Between EMGs train
        idx_all_cond=[idx_dir,idx_pos,idx_dist];
        idx_train=ismember(idx_dist,unique(info.idx_cycles_train));
        r_EMG_train=CCA_RNN_M1(Output_RNN(idx_train,:),idx_all_cond(idx_train,:),Output_edited(idx_train,:),idx_all_cond(idx_train,:));

        %% Between EMG test
        idx_test=ismember(idx_dist,unique(info.idx_cycles_test));
        r_EMG_test=CCA_RNN_M1(Output_RNN(idx_test,:),idx_all_cond(idx_test,:),Output_edited(idx_test,:),idx_all_cond(idx_test,:));

        CC_EMG(iNet,:)=[mean(r_EMG_train),mean(r_EMG_test)];


        %% control to show that a random model (shuffled RNN PCs) is not
        % well correlated
        r_control=CCA_RNN_M1(scores(:,randperm(size(states,2))),idx_all_cond,scores_M1,cond_idx_M1);
        corr_CC_control(iNet)=mean(r_control);

        %r=CCA_RNN_M1(scores,idx_all_cond,scores_M1,cond_idx_M1);
        %% only for test trials
        idx_test_M1=ismember(cond_idx_M1(:,3),unique(info.idx_cycles_test));
        r=CCA_RNN_M1(scores(idx_test,:),idx_all_cond(idx_test,:),scores_M1(idx_test_M1,:),cond_idx_M1(idx_test_M1,:));
        corr_CC_internal(iNet)=mean(r);

        %% prepare for dPCA
        % dPCA Prep
        prepdata = get_preparation(states,idx_dir, idx_pos, idx_dist,exec2);

        figure(figW)
        %% Euclidean distance between trajectories
        Dist_all_prep(:,:,iNet) = Distances_across_conditions(prepdata.scores(:,1:ndims),prepdata.ndir,prepdata.npos,prepdata.ndist);
        
       

        if strcmp(ff(iNet).name,'Trained_EMG_same_Drake_14.mat') || ...
                strcmp(ff(iNet).name,'Trained_EMG_different_Drake_12.mat')  || ...
                strcmp(ff(iNet).name,'Trained_M1_same_Cousteau_1.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_different_Cousteau_10.mat') ||...
                strcmp(ff(iNet).name,'Trained_EMG_EMG_different_Drake_18.mat') ||...
                strcmp(ff(iNet).name,'Trained_EMG_EMG_same_Drake_13.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_same_variant_height_Drake_1.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_same_variant_slope_Drake_15.mat')

            states2=states-mean(states);
            states2=states2./repmat(range(states2)+5,size(states,1),1);
            [~,PC_this_example,~,~,explained]=pca(states2); 
            PC_this_example=PC_this_example-PC_this_example(1,:);

            figure(figW)

            subplot(4,4,4+plot_column)
            dt = 10;

            colour_dist=plasma(numel(dists));
            %% plot first and last distances
            for i_dist=1:4:5
                idx=find(idx_dir==2 & idx_pos==1 & idx_dist==dists(i_dist));
                hold on
                plot3(PC_this_example(idx,1),PC_this_example(idx,2),PC_this_example(idx,3),'Color',colour_dist(i_dist,:))
                plot3(PC_this_example(idx(1),1),PC_this_example(idx(1),2),PC_this_example(idx(1),3),'.','MarkerSize',30,'Color',colour_dist(i_dist,:))
                plot3(PC_this_example(idx(100*dt:end-40*dt),1),PC_this_example(idx(100*dt:end-40*dt),2),PC_this_example(idx(100*dt:end-40*dt),3),'Color',colour_dist(i_dist,:),'LineWidth',3)
                title(['VE = ', num2str(round(sum(explained(1:3)))),'%'])
            end
            view(64.5239,15.9280)

            Inputs_all=[info.Input,info.Test_input];
            save(['.\..\..\..\Output_files\Scores_' ff(iNet).name],'PC_this_example','idx_dir','idx_pos','idx_dist','idx_Ncycle','trials_idx','Inputs_all')

            if plot_supp && ~isempty(prep_fig) 
                figure(prep_fig)
                plot_preparation_all_conditions(prepdata.scores,prepdata.ndir, prepdata.npos,prepdata.ndist,plot_column)
                title(['VE = ', num2str(round(sum(prepdata.explained(1:3)))),'%'])
                figure(figW)

            end

        end

        

        if  strcmp(region_name,'SMA') && (strcmp(ff(iNet).name, 'Trained_M1_different_Cousteau_10.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_same_Cousteau_1.mat') ||...
                strcmp(ff(iNet).name,'Trained_EMG_EMG_different_Drake_18.mat') ||...
                strcmp(ff(iNet).name,'Trained_EMG_EMG_same_Drake_13.mat')||...
                strcmp(ff(iNet).name,'Trained_M1_same_variant_height_Drake_1.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_same_variant_slope_Drake_15.mat'))
            figure(figW)
            subplot(4,4,8+plot_column)
            plot_init = 1;
        else
            %figure
            subplot(4,4,8+plot_column)
            plot_init = 0;
        end

        
        if plot_supp && ~isempty(plot_supp_figs.LDS) && (strcmp(ff(iNet).name, 'Trained_EMG_same_Cousteau_5.mat') || strcmp(ff(iNet).name,'Trained_EMG_different_Cousteau_1.mat'))
            plot_LDS = 1;
        else
            plot_LDS = 0;
            %plot_supp_figs.LDS=[];
        end

        [Angle_disc_rhyth(iNet),Init_cond_t(start:start+3,:),Dist2Att]=RNNs_predictions(states,idx_dir,idx_pos,idx_dist,exec2,idx_Ncycle,plot_column,plot_init,plot_LDS,plot_supp_figs.LDS);
        

        start=start+4;

        %% dPCA examples
        if plot_supp && (strcmp(ff(iNet).name, 'Trained_EMG_same_Drake_12.mat') ||...
                strcmp(ff(iNet).name,'Trained_EMG_different_Drake_10.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_same_Cousteau_1.mat') ||...
                strcmp(ff(iNet).name,'Trained_M1_different_Cousteau_10.mat'))
         %if plot_supp
            figure(dpca_fig)
            %figure
            do_plot=1;
        else
            do_plot=0;

        end
        [Var,Percentage_all_prep(iNet,:)]=dPCA_across_conditions(prepdata.FR-mean(prepdata.FR),prepdata.ndir,prepdata.npos,prepdata.ndist,do_plot,plot_column);
        Var_dPCA(iNet)=Var(end);
        Dist2Att_all(1:size(Dist2Att,1),iNet,:)=mean(Dist2Att(:,:,:),2); % case N cycle 0.5


    end

    clear Bend
end


SuccesfulNets=sum(R2(:,2)>=0.8);
disp(['Succesfully trained networks = ' num2str(SuccesfulNets) ' of ' num2str(Nnetworks)])


if strcmp(region_name,'M1') && plot_supp && strcmp(animal,'Cousteau') && ~isempty(plot_supp_figs.LDS)
    %% PLot LDS results
    figure(plot_supp_figs.LDS)
    subplot(2,3,plot_column)
    title(animal)
    epochs2=epochs_all;
    epochs2(epochs_all==0)=nan;
    colour_epoch=[255 255 255;0,90,116;74,148,159;196,196,196; 244,119,127;147,0,58]./255;
    ms=10;
    tstart=-100*ms;
    Ncond=20;
    max_l=round(max(t_end)*ms);
    imagesc([tstart max_l],[1 Ncond],median(epochs2(1:(max_l-tstart)/ms,:,:),3,'omitnan')')
    hold on
    plot([0 0],[0 Ncond],'Color',[0 0 0],'LineWidth',2)
    t_2=reshape([t_end,t_end]',Ncond*2,1)*ms;
    tendexec=reshape([(1:Ncond)-0.5;(1:Ncond)+0.5],Ncond*2,1);
    plot(t_2,tendexec,'Color',[0 0 0],'LineWidth',2)
    colormap(colour_epoch)
    clim([0 5])
    box off
    xlabel('Time to movement onset [ms]')
    ylabel('Condition')
    cbh = colorbar ; %Create Colorbar
    cbh.Ticks = linspace(0.5,4.5,6); %Create 8 ticks from zero to 1
    cbh.TickLabels = {'','only contraction','rotation+ contraction','only rotation','rotation+ expansion','only expansion'} ;
    xlim([tstart max_l+1000])
    figure(figW)
end

corr_CC=[corr_CC_internal,corr_CC_control,CC_EMG];


%% define outputs
Results.Angle_rot=Angle_rot;
Results.R2=R2;
Results.Dist_all_prep=Dist_all_prep;
Results.Angle_disc_rhyth=Angle_disc_rhyth;
Results.SuccesfulNets=SuccesfulNets;
Results.corr_CC=corr_CC;
Results.Percentage_all_prep=Percentage_all_prep;
Results.Init_cond_t=Init_cond_t;
Results.Dist2Att_all=Dist2Att_all;
Results.Var_dPCA=Var_dPCA;
end

