%% =====================================================================
%  Part 3: periodic orbits of the other symmetry types
%          (simulation with ode45, then continuation in r)
%  Stand-alone: loads the equilibria saved by the equilibrium script
%  (Equlibria_with__branching_off.mat). Uses from that file:
%    funcs, in, nstrains, eq_1234ref, bifind_1234
%  Helper functions (same folder): fix_basis, po_sim_subspace,
%    po_symmetry_type, po_sym_conditions, correct_ini_symsim, po_case_run
%  and permfix.m (repository root)
%
%  Types (H,K) and the relations they impose (y_{g(i)}(t+q)=y_i(t)):
%    #1 (Vd,Vd)        y1=y3, y2=y4                         branch from Hopf on (13)(24)
%    #2 (D4,Vd)        + y2(t)=y1(t+T/2)                     branch from Hopf on (1234)
%    #3 (D4,D4)        y1=y2=y3=y4
%    #4 (D1p,D1p)      y1=y3 only
%    #5 (Vd,D1p)       y1=y3, y4(t)=y2(t+T/2)
%    #6 (D1s,D1s)      y1=y2, y3=y4
%    #7 (Ve,D1s)       y1=y2, y3=y4, y3(t)=y1(t+T/2)
%    #8 (Z4~,1)        y_{k+1}(t)=y_k(t-T/4)  (rotating wave)
%    #9 (Z2~,1)        y3(t)=y1(t+T/2), y4(t)=y2(t+T/2)
%    #10 (Z2~,1)       y2(t)=y1(t+T/2), y4(t)=y3(t+T/2)
%    #11 (Z2~,1)       y3(t)=y1(t+T/2)
%
%  Each case simulates inside the fixed-point subspace Fix(K) of its
%  spatial symmetry (exact reduction, so the orbit cannot leave it), from
%  an initial condition with the pattern of the case. Spatio-temporal
%  relations cannot be imposed in a simulation; the script detects them
%  afterwards (po_symmetry_type) and imposes exactly the detected ones
%  during continuation (po_sym_conditions). The type actually found may
%  therefore differ from the target type of the case.
%  =====================================================================
%% Load equilibria
clear
ddebiftool_path(fullfile('ddebiftool_snapshot'));
load('Equlibria_with__branching_off.mat')
%% Common settings
par0=eq_1234ref.point(1).parameter;        % gamma and e as in the equilibrium script
e=par0(in.e);
r_1234=arrayfun(@(p)p.parameter(in.r),eq_1234ref.point);
E1234=@(r)eq_1234ref.point(find(abs(r_1234-r)==min(abs(r_1234-r)),1)).x;
% Hopf point of (1234) = detected bifurcation with the largest r (28.46 for e=0.004)
r_bif_1234=arrayfun(@(i)eq_1234ref.point(i).parameter(in.r),bifind_1234);
r_hopf_1234=max(r_bif_1234);
fprintf('Hopf point of (1234) at r=%g\n',r_hopf_1234);
r_list=[2,3,5,10,20];                      % tried in this order
r_list=r_list(r_list<r_hopf_1234);         % no stable equilibrium: r_H < r < Hopf of (1234)
parbd_po={'min_bound',[in.gamma,0; in.r,1.0],'max_bound',[in.gamma,1; in.r,30],...
    'max_step',[in.gamma,0.05; in.r,0.2; 0,0.2]};
simopts={'t_transient',300/e,'t_observe',60/e,'RelTol',1e-10,'AbsTol',1e-14};
contopts={'corpar',in.r,'step',0.02,'degree',4,'intervals',120,...
    'extracolumns','auto','matrix','sparse','print_residual_info',true,...
    'use_tangent',true,'minimal_angle',0,'steplength_minimum',1e-3,...
    'eigmatrix','sparse','max_number_of_eigenvalues',3*nstrains,...
    'plot_measure',{@(p)p.parameter(in.r),@(p)max(p.profile(1,:))},...
    'stops',{@(p)p(end).period*p(end).parameter(in.e)>100||p(end).period<=0},...
    parbd_po{:}};
env=struct('funcs',funcs,'in',in,'nstrains',nstrains,'par0',par0,'E1234',E1234,...
    'r_list',r_list,'simopts',{simopts},'contopts',{contopts},'nsteps',200,...
    'continue_known',false,...   % set true to recompute types #1 and #2 from simulations
    'figno',30);
% initial conditions: x = state of the (1234) equilibrium at the same r;
% fy, fz multiply the y- and z-components strain by strain
mk=@(x,fy,fz)[x(1:4).*fy(:);x(5:8).*fz(:);x(9:12)];
small=@(x)[1e-3*x(1)*randn(4,1);zeros(8,1)];   % breaks exact symmetry in the full space
rng(1);
res=struct([]);
%% Case 3: (D4,D4) synchronous, y1=y2=y3=y4
cs=struct('name','#3 (D4,D4) synchronous','classes',{{[1,2,3,4]}},...
    'x0',@(x)mk(x,[1.3,1.3,1.3,1.3],[1,1,1,1]));
res=[res,po_case_run(cs,env)];
%% Case 4: (D1p,D1p), y1=y3 only
cs=struct('name','#4 (D1p,D1p) y1=y3','classes',{{[1,3],2,4}},...
    'x0',@(x)mk(x,[1.1,0.95,1.1,0.85],[1,1,1,1]));
res=[res,po_case_run(cs,env)];
%% Case 5: (Vd,D1p), y1=y3 and y4(t)=y2(t+T/2)  (same subspace as case 4)
cs=struct('name','#5 (Vd,D1p) y1=y3, 2 and 4 alternate','classes',{{[1,3],2,4}},...
    'x0',@(x)mk(x,[1,1.5,1,0.5],[1,0.9,1,1.1]));
res=[res,po_case_run(cs,env)];
%% Case 6: (D1s,D1s), y1=y2, y3=y4 (adjacent pairs)
cs=struct('name','#6 (D1s,D1s) y1=y2, y3=y4','classes',{{[1,2],[3,4]}},...
    'x0',@(x)mk(x,[1.8,1.8,0.05,0.05],[1,1,1,1]));
res=[res,po_case_run(cs,env)];
%% Case 7: (Ve,D1s), y1=y2, y3=y4, y3(t)=y1(t+T/2)  (same subspace as case 6)
cs=struct('name','#7 (Ve,D1s) adjacent pairs alternate','classes',{{[1,2],[3,4]}},...
    'x0',@(x)mk(x,[1.5,1.5,0.5,0.5],[0.9,0.9,1.1,1.1]));
res=[res,po_case_run(cs,env)];
%% Case 8: (Z4~,1) rotating wave, succession 1->2->3->4 (full space)
th=(0:3)*pi/2;
cs=struct('name','#8 (Z4~,1) rotating wave','classes',{{1,2,3,4}},...
    'x0',@(x)mk(x,1+0.9*cos(th),1+0.3*sin(th))+small(x));
res=[res,po_case_run(cs,env)];
%% Case 9: (Z2~,1), y3(t)=y1(t+T/2), y4(t)=y2(t+T/2) (full space)
cs=struct('name','#9 rotation by pi as half-period shift','classes',{{1,2,3,4}},...
    'x0',@(x)mk(x,[1.5,1.2,0.5,0.8],[1,1,1,1])+small(x));
res=[res,po_case_run(cs,env)];
%% Case 10: (Z2~,1), y2(t)=y1(t+T/2), y4(t)=y3(t+T/2) (full space)
cs=struct('name','#10 edge reflection as half-period shift','classes',{{1,2,3,4}},...
    'x0',@(x)mk(x,[1.5,0.5,1.3,0.7],[1,1,1,1])+small(x));
res=[res,po_case_run(cs,env)];
%% Case 11: (Z2~,1), y3(t)=y1(t+T/2) (full space)
cs=struct('name','#11 diagonal reflection as half-period shift','classes',{{1,2,3,4}},...
    'x0',@(x)mk(x,[1.5,1.1,0.5,0.95],[1,1,1,1])+small(x));
res=[res,po_case_run(cs,env)];
%% Summary
fprintf('\n%-45s %6s  %s\n','case','r','result');
for k=1:numel(res)
    for j=1:numel(res(k).r)
        fprintf('%-45s %6g  %s %s\n',res(k).name,res(k).r(j),res(k).status{j},res(k).label{j});
    end
end
%% Plot all continued branches (max y_1 against r, filled = stable)
figure(31);clf;hold on
for k=1:numel(res)
    if isempty(res(k).branch)
        continue
    end
    rr=arrayfun(@(p)p.parameter(in.r),res(k).branch.point);
    my=arrayfun(@(p)max(p.profile(1,:)),res(k).branch.point);
    h=plot(rr,my,'-','DisplayName',res(k).name);
    st=res(k).nunst(:)'==0;
    plot(rr(st),my(st),'o','Color',h.Color,'MarkerFaceColor',h.Color,'HandleVisibility','off');
    plot(rr(~st),my(~st),'o','Color',h.Color,'HandleVisibility','off');
end
xlabel('$r$','Interpreter','latex');ylabel('$\max y_1$','Interpreter','latex');
legend('Location','best');
%%
save('po_sym_results.mat','res','env');
