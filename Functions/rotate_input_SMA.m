function NetParams=rotate_input_SMA(NetParams,Ncycles)
%NetParams.B has 7 columns, from which, column 6 corresponds to the set of
%weights of discrete movements

%column 7 corresponds to the set of
%weights of rhythmic movements


%alpha=pi/2-(pi/2)*([0.5 1 2 4 7]-0.5)/6.5;

% og in code
alpha=pi/2-(pi/2)./(1+exp(4-2*[0.5 1 2 4 7]));

%alpha=(exp(0.5*(0.5-[0.5 1 2 4 7])))*pi/2;
%Ncycle=[0.5 1 2 4 7];

%% Linear 
%alpha=fliplr(Ncycle);
%% log
%alpha=log(Ncycle(end))-log(Ncycle);
%% decaying exp
%alpha=(exp(1./((Ncycle)))-exp(1./((Ncycle(end)))));


%alpha=(pi/2)*alpha./max(alpha);

if isnan(Ncycles) || Ncycles==0.5 || Ncycles==7
    % leave angles as they are so extreme are orthogonal
    return
elseif Ncycles==1
    % because input of discrete movement will be on, column 7 will need to
    % change. Here we rotate the set of weights of rhythmic movements'
    % input for almost 90 degrees. 
    NetParams.B(:,7)=rotate_n_dimensional_vector(NetParams.B(:,6),alpha(2));
elseif Ncycles==2
    % for both rhythmic movements, we change its corresponding set of
    % weight
    NetParams.B(:,6)=rotate_n_dimensional_vector(NetParams.B(:,6),alpha(3));
elseif Ncycles==4
    NetParams.B(:,6)=rotate_n_dimensional_vector(NetParams.B(:,6),alpha(4));

end

end