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
    [1.7145,    0.004,        40,           0.02,            10,         0.7         0  ];
[nstrains,nvar]=deal(4,3);
ndim=nstrains*nvar;
x0=[0.04656;0.35344;0.04656; 0.35344;...
    0.073925; 0.37732; 0.073925; 0.37732;...
     0.56366; 0.43363; 0.56366; 0.43363]; % x is nstrains x nvar
    parbd={'min_bound',[in.gamma, 0;  in.r,0.0],...
    'max_bound',   [in.gamma, 1;     in.r, 3.5],...
    'max_step',    [in.gamma, 0.05;   in.r, 0.05; 0,0.05]};
%%
% par(in.r)=par(in.beta)/(par(in.mu)+par(in.sigma))
%par(in.e)=par(in.mu)/(par(in.mu)+par(in.sigma));
funcs=set_symfuncs(@dengue_fever_sym,'sys_tau',@()[]);
%% Tracking a branch of equilirium points
% 
cndv_13_24=[permfix('stst','p13',nstrains,'v','perm',[1,3]),...
           permfix('stst','p24',nstrains,'v','perm',[2,4])];
cnd_13_24=[permfix('stst','p13',nstrains,'x','perm',[1,3]),...
           permfix('stst','p24',nstrains,'x','perm',[2,4])];
eq40=dde_sys_cond_create('name','all_eq0','reference',false,'fun',@(x)x,'args',{'x',4});
[fun_13_24_br2,eqy_13_24_br2,suc0]=SetupStst(funcs,...
    'parameter',par,'x',x0,...
    'contpar',in.r,'step',0.05,parbd{:},...
    'extracolumns','auto','extra_condition',true,...
    'usercond',[cnd_13_24],'initcond',[cnd_13_24,cndv_13_24],...
    'outputfuncs',true);
eqy_13_24_br2=br_rvers(eqy_13_24_br2);
figure(1600)
hold on
eqy_13_24_br2=br_contn(fun_13_24_br2,eqy_13_24_br2,100);
%eqy_13_24_br2=br_rvers(eqy_13_24_br2);
%eqy_13_24_br2=br_contn(fun_13_24_br2,eqy_13_24_br2,100);
[eqy_13_24_br2,nunst_y13_40]=br_stabl(fun_13_24_br2,eqy_13_24_br2,0,0);
%%
[eqy_13_24_br2ref,eq_13_40tests,bifs_12_34,bifloc_y13_40]=...
    MonitorChange(fun_13_24_br2,eqy_13_24_br2,'min_iterations',7);
%% plot stability
xpar_13_24_br2=arrayfun(@(x)x.parameter(in.r),eqy_13_24_br2ref.point);
ypar_y13_40=arrayfun(@(p)sum(p.x(end-3:end)),eqy_13_24_br2ref.point);
figure(1600)
hold on
plot(xpar_13_24_br2,ypar_y13_40,'LineWidth',2)
%%
 