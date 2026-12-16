clear;
% base=[pwd(),filesep(),'..',filesep(),'DDE_Biftool_Nov2025',filesep()];
ddebiftool_path(fullfile('ddebiftool_snapshot'));
format compact
format short g
%%
parnames = {'r',  'e',  'beta',   'mu',   'sigma',   'gamma',  'tau_delay'};
cind = [parnames; num2cell(1:length(parnames))];
in = struct(cind{:});
par([in.r,      in.e,     in.beta,        in.mu,      in.sigma,     in.gamma,  in.tau_delay])=... 
    [1.6681,    0.004,        40,           0.02,            10,         0.7         0  ];
[nstrains,nvar]=deal(4,3);
ndim=nstrains*nvar;
x0=[0.40026;0.00034737;0.40026;0;...
    0.40036;0.00057906;0.40036;0;...
    0.40057; 0.5719;0.40057;0.57179]; % x is nstrains x nvar
    parbd={'min_bound',[in.gamma, 0;  in.r,0.0],...
    'max_bound',   [in.gamma, 1;     in.r, 3.5],...
    'max_step',    [in.gamma, 0.05;   in.r, 0.05; 0,0.05]};
%%
% par(in.r)=par(in.beta)/(par(in.mu)+par(in.sigma))
%par(in.e)=par(in.mu)/(par(in.mu)+par(in.sigma));
funcs=set_symfuncs(@dengue_fever_sym,'sys_tau',@()[]);
%% Tracking a branch of equilirium points
% We impose that all components are 0
eq40=dde_sys_cond_create('name','all_eq0','reference',false,'fun',@(x)x,'args',{'x',4});
[fun_y_13_40,eqy_13_40,suc0]=SetupStst(funcs,...
    'parameter',par,'x',x0,...
    'contpar',in.r,'step',0.05,parbd{:},...
    'extracolumns','auto','extra_condition',true,...
    'usercond',eq40,'outputfuncs',true);
figure(1600)
hold on
eqy_13_40=br_contn(fun_y_13_40,eqy_13_40,30);
eqy_13_40=br_rvers(eqy_13_40);
eqy_13_40=br_contn(fun_y_13_40,eqy_13_40,30);
[eqy_13_40,nunst_y13_40]=br_stabl(fun_y_13_40,eqy_13_40,0,0);
%%
[eqy_13_40ref,eq_13_40tests,bifs_12_34,bifloc_y13_40]=...
    MonitorChange(fun_y_13_40,eqy_13_40,'min_iterations',7);
%% plot stability
xpar_y13_40=arrayfun(@(x)x.parameter(in.r),eqy_13_40ref.point);
ypar_y13_40=arrayfun(@(p)sum(p.x(end-3:end)),eqy_13_40ref.point);
figure(1600)
hold on
plot(xpar_y13_40,ypar_y13_40,'LineWidth',2)
%%
save('starting_from_13_40.mat')