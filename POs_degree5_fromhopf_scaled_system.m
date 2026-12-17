clear
%load('Equlibria_with__branching_off.mat')
ddebiftool_path(fullfile('ddebiftool_snapshot'));
format compact
format short g
load('Equlibria_with__branching_off_rescale.mat')


%% Periodic orbits from the Hopf on (13)(24): spatial symmetry y1=y3, y2=y4 for all t
% eq_13_24_br2ref ; eq_13_24_br2tests; bifind_13_24
parbd_po={'min_bound',[in.gamma,0; in.r,1.0],'max_bound',[in.gamma,1; in.r,40],...
    'max_step',[in.gamma,0.05; in.r,0.2; 0,0.2]};
cnd_po_13_24=[permfix('psol','po13',nstrains,'profile','perm',[1,3]),...
    permfix('psol','po24',nstrains,'profile','perm',[2,4])];
ihopf_13_24=bifind_13_24(3);
[fun_po_13_24,po_13_24,suc_po1]=SetupPsol(funcs,eq_13_24_br2ref,ihopf_13_24,...
    'usercond',cnd_po_13_24,'extracolumns','auto','outputfuncs',true,...
    'degree',4,'intervals',40,'print_residual_info',true,...
    'plot_measure',{@(p)p(end).parameter(in.r),@(p)max(p.profile(1,:))},...
    'stops',{@(p)p(end).period*p(end).parameter(in.e)>100},parbd_po{:});
%%
fprintf('Periodic orbits from the Hopf on (13)(24)\n');
figure(2);clf;hold on
xlabel('r');ylabel('max y_1')
po_13_24=br_contn(fun_po_13_24,po_13_24,2);
[po_13_24,nunst_po_13_24]=br_stabl(fun_po_13_24,po_13_24,'exclude_trivial',true,...
    'max_number_of_eigenvalues',ndim,'recompute',true);
%%

%% Periodic orbits from the Hopf on (1234): symmetry (13)(24) with half-period shift
% y1=y3, y2=y4 for all t, and y2(t)=y1(t+T/2): this is the alternating orbit
%eq_1234ref; eq_1234tests; bifind_1234

cnd_po_alt=[permfix('psol','po13',nstrains,'profile','perm',[1,3]),...
    permfix('psol','po24',nstrains,'profile','perm',[2,4]),...
    permfix('psol','po12h',nstrains,'profile','perm',[1,2],'shift',[1,2])];
parbd_po={'min_bound',[in.gamma,0; in.r,1.0],'max_bound',[in.gamma,1; in.r,40],...
    'max_step',[in.gamma,0.05; in.r,0.2; 0,0.2]};
ihopf_1234=bifind_1234(1) % hopf at r=28.46
[fun_po_alt,po13_24,suc_po2]=SetupPsol(funcs,eq_1234ref,ihopf_1234,...
    'usercond',cnd_po_alt,'extracolumns','auto','outputfuncs',true,...
    'degree',5,'intervals',200,'print_residual_info',...
    true,'minimal_angle',0.00,'steplength_minimum',1e-3,...
    'plot_measure',{@(p)p(end).parameter(in.r),@(p)max(p.profile(1,:))},...
    'stops',{@(p)p(end).period*p(end).parameter(in.e)>100},parbd_po{:});
%%
%po13_24=br_rvers(po13_24);
%load('POs_sol_from_Hopf_scaled_sysm_v5.mat')
load('POs_sol_from_Hopf_scaled_sysm_v7.mat')
po13_24.parameter.min_bound(end)=1.79
%
po13_24.parameter.max_step(:,2)=[0.05; 0.05;1e-3];
po13_24.method.continuation.steplength_minimum=1e-3
po13_24.method.continuation.minimal_angle=0

figure(2)%;clf;
pax=gca;
xlabel(pax,'$r$','Interpreter','latex');
ylabel(pax,'$\max y_1$','Interpreter','latex');
[po13_24,suc]=br_contn(fun_po_alt,po13_24,100,'ax',pax);
% %%
% [po13_24,nunst_po_13_24]=br_stabl(fun_po_alt,po13_24,'exclude_trivial',true,...
%     'max_number_of_eigenvalues',ndim,'recompute',true);

%%
% po13_24=br_remove_extracolumns(po13_24);
% po_13_24=br_remove_extracolumns(po_13_24);
%save('POs_sol_from_Hopf_scaled_sysm.mat')
%%
%save('POs_sol_from_Hopf_scaled_sysm_v3.mat')

po13_24=br_remove_extracolumns(po13_24);
%save('POs_sol_from_Hopf_scaled_sysm_v4.mat')
% save('POs_sol_from_Hopf_scaled_sysm_v5.mat')
%save('POs_sol_from_Hopf_scaled_sysm_v6s.mat')
%save('POs_sol_from_Hopf_scaled_sysm_v7.mat')