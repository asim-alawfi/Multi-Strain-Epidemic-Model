%% Periodic orbits of the multi-strain model (Jan's elarge/POs_dengue.m,
%  rewritten to start from the equilibria in Equlibria_with__branching_off.mat)
%
%  1. Hopf bifurcation on the (13)(24) equilibrium branch -> branch of
%     periodic orbits with y1=y3, y2=y4 (continued in r).
%  2. Simulation with ode45 at a value of r where no equilibrium is stable
%     -> the orbit it settles on is used to start a second branch, which is
%     continued in r in both directions.
%  Run from the folder of the equilibrium script. Needs correct_ini_ode45sol.m
%  from the elarge folder (added at the END of the path below, so that your
%  own dengue_fever_sym.m and permfix.m are used, not the copies in elarge).
clear
ddebiftool_path(fullfile('ddebiftool_snapshot'));
addpath(fullfile(pwd,'elarge'),'-end');
format compact
format short g
load('Equlibria_with__branching_off.mat')
e=par(in.e);
% our y is the unscaled prevalence; plots use y/e (order one)
parbd_po={'min_bound',[in.gamma,0; in.r,1.0],'max_bound',[in.gamma,1; in.r,30],...
    'max_step',[in.gamma,0.05; in.r,0.2; 0,0.2]};
use_sym=true;   % impose the symmetry of the orbits during continuation
%% find the Hopf bifurcation on the (13)(24) equilibrium branch
% among the detected bifurcations, take the first one with a complex critical
% eigenvalue at a biologically relevant point (all y_i>=0)
eq13=eq_13_24_br2ref;
indhopf=[];
for i=bifind_13_24(:)'
    p=eq13.point(i);
    if ~isfield(p,'stability') || isempty(p.stability)
        continue
    end
    l0=p.stability.l0;
    [~,j]=min(abs(real(l0)));
    if abs(imag(l0(j)))>1e-8 && all(p.x(1:nstrains)>=-1e-10)
        indhopf=i;
        break
    end
end
if isempty(indhopf)
    indhopf=bifind_13_24(1);   % as in the periodic-orbit script
end
fprintf('Hopf bifurcation on (13)(24) at r=%g\n',eq13.point(indhopf).parameter(in.r));
%% branch of periodic orbits from the Hopf point (y1=y3, y2=y4 for all t)
cnd_po_13_24=[permfix('psol','po13',nstrains,'profile','perm',[1,3]),...
    permfix('psol','po24',nstrains,'profile','perm',[2,4])];
symargs={};
if use_sym
    symargs={'usercond',cnd_po_13_24,'extracolumns','auto'};
end
[fun_psol13,psol13,suc]=SetupPsol(funcs,eq13,indhopf,symargs{:},'outputfuncs',true,...
    'degree',4,'intervals',80,'print_residual_info',1,'step',0.2,parbd_po{:},...
    'plot_measure',{@(p)p(end).parameter(in.r),@(p)max(p.profile(1,:))},...
    'stops',{@(p)p(end).period*p(end).parameter(in.e)>100});
%%
figure(2);clf;ax2=gca;
xlabel(ax2,'r');
ylabel(ax2,'max(y_1)')
psol13=br_contn(fun_psol13,psol13,100,'ax',ax2);
[psol13,pnunst13]=br_stabl(fun_psol13,psol13,'exclude_trivial',true,...
    'max_number_of_eigenvalues',ndim,'recompute',true);
%% plot example orbits (strain 1 solid, strain 2 dashed; y scaled by 1/e)
plot_orbits(psol13,in,e,ndim,false);
%% run simulation at a value of r where no equilibrium is stable
% r_H < r < Hopf of (1234) (28.46 for e=0.004); start near the unstable
% fully symmetric equilibrium with a random relative perturbation
r_sim=2.5;
r_1234=arrayfun(@(p)p.parameter(in.r),eq_1234ref.point);
[~,isim]=min(abs(r_1234-r_sim));
pt=eq_1234ref.point(isim);
fprintf('simulation at r=%g\n',pt.parameter(in.r));
Fode45=@(t,X)funcs.wrap_rhs(X,pt.parameter);
level=pt.x(1);   % Poincare section: y1 crosses its equilibrium value upwards
opts=odeset('RelTol',1e-10,'AbsTol',1e-14,'Events',@(t,x)event_y1(x,level));
rng(1);
h=1e-1;
dev=2*(rand(size(pt.x))-0.5);
xini=pt.x.*(1+h*dev);
sol=ode45(Fode45,[0,2e2/e],xini,opts);
%% one period of the orbit: smallest number of section crossings after which it repeats
nk=min(10,numel(sol.xe)-1);
kper=find(arrayfun(@(k)norm(sol.ye(:,end)-sol.ye(:,end-k))<1e-3*norm(sol.ye(:,end)),1:nk),1);
if isempty(kper)
    error('simulation has not settled on a periodic orbit; increase the integration time');
end
sol.xe=sol.xe([end-kper,end]);
sol.ye=sol.ye(:,[end-kper,end]);
T=sol.xe(2)-sol.xe(1);
t=linspace(sol.xe(1),sol.xe(2),10001);
y=deval(sol,t);
figure(3);clf;pax=gca;
plot(pax,t-t(1),y(1:4,:)/e);
legend(pax,'y_1/e','y_2/e','y_3/e','y_4/e');
title(pax,sprintf('r=%g, period T=%g',pt.parameter(in.r),T));
drawnow
%% symmetry of the simulated orbit
yh=deval(sol,sol.xe(1)+mod(t-sol.xe(1)+T/2,T));
sc=max(abs(y(1,:)));
symres=[max(abs(y(1,:)-y(3,:))),max(abs(y(2,:)-y(4,:))),max(abs(y(2,:)-yh(1,:)))]/sc;
fprintf('relative residuals: |y1-y3|=%.1e, |y2-y4|=%.1e, |y2(t)-y1(t+T/2)|=%.1e\n',symres);
cnd_po_alt=[permfix('psol','po13',nstrains,'profile','perm',[1,3]),...
    permfix('psol','po24',nstrains,'profile','perm',[2,4]),...
    permfix('psol','po12h',nstrains,'profile','perm',[1,2],'shift',[1,2])];
symargs={};
if use_sym && all(symres<1e-2)
    fprintf('orbit is alternating (y1=y3, y2=y4, y2(t)=y1(t+T/2)): imposing this symmetry\n');
    symargs={'usercond',cnd_po_alt,'extracolumns','auto'};
end
%% branch of periodic orbits through the simulated orbit
[fun_po13_24,po13_24,suc]=correct_ini_ode45sol(funcs,sol,in.r,pt.parameter,...
    symargs{:},'outputfuncs',true,...
    'corpar',in.r,'matrix','sparse',parbd_po{:},'step',0.05,...
    'degree',4,'intervals',200,'print_residual_info',true,...
    'use_tangent',true,'minimal_angle',0,'steplength_minimum',1e-3,...
    'max_number_of_eigenvalues',ndim,'eigmatrix','sparse',...
    'plot_measure',{@(p)p.parameter(in.r),@(p)max(p.profile(1,:))},...
    'stops',{@(p)p(end).period*p(end).parameter(in.e)>100|p(end).period<=0});
%%
figure(2);clf;pax=gca;
xlabel(pax,'$r$','Interpreter','latex');
ylabel(pax,'$\max y_1$','Interpreter','latex');
po13_24=br_contn(fun_po13_24,po13_24,100,'ax',pax);
po13_24=br_rvers(po13_24);
po13_24=br_contn(fun_po13_24,po13_24,100,'ax',pax);
%%
[po13_24,pnunst13_24]=br_stabl(fun_po13_24,po13_24,'exclude_trivial',true,...
    'max_number_of_eigenvalues',ndim,'recompute',true);
%%
save('po_dengue_results.mat')
%% plot example orbits (backwards along the branch)
plot_orbits(po13_24,in,e,ndim,true);
%% bifurcation diagram: equilibria (y_1/e) and periodic orbits (max y_1/e)
figure(1);clf;hold on
eqbr={eq_y2_0,'(1=2=3=4=0)';eq_1234ref,'(1234)';eq_13_240ref,'(13)(2=4=0)';...
    eq_13_24_br2ref,'(13)(24)';eq_12_340ref,'(12)(3=4=0)';eq_13_40br2ref,'(13)(4=0)'};
for k=1:size(eqbr,1)
    br=eqbr{k,1};
    rr=arrayfun(@(p)p.parameter(in.r),br.point);
    yy=arrayfun(@(p)p.x(1)/e,br.point);
    yy(~arrayfun(@(p)all(p.x(1:nstrains)>=-1e-10),br.point))=NaN;   % y_i<0 not shown
    plot(rr,yy,'-','Color',0.6*[1,1,1],'HandleVisibility','off');
end
pobr={psol13,pnunst13,'r','from Hopf on (13)(24)';...
    po13_24,pnunst13_24,'b','through simulated orbit'};
for k=1:size(pobr,1)
    br=pobr{k,1};
    stb=pobr{k,2}(:)'==0;
    rr=arrayfun(@(p)p.parameter(in.r),br.point);
    my=arrayfun(@(p)max(p.profile(1,:))/e,br.point);
    plot(rr,my,'-','Color',pobr{k,3},'DisplayName',['periodic orbits ',pobr{k,4}]);
    plot(rr(stb),my(stb),'o','Color',pobr{k,3},'MarkerFaceColor',pobr{k,3},...
        'MarkerSize',4,'HandleVisibility','off');
end
xlabel('$r$','Interpreter','latex');
ylabel('$y_1/e$ (equilibria), $\max y_1/e$ (periodic orbits)','Interpreter','latex');
title('filled markers: stable periodic orbits; grey: equilibria');
legend('Location','best');
set(gca,'FontSize',12);
%%
% exportgraphics(figure(1),'bifdiagram_r.pdf','ContentType','vector')
%% local functions
function [value,isterminal,direction]=event_y1(x,level)
% Poincare section y1=level, crossed upwards, integration continues
value=x(1)-level;
isterminal=0;
direction=1;
end
function plot_orbits(brplt,in,e,ndim,backwards)
% animate the profiles along a branch: strain 1 (y1/e,z1,w1) solid,
% strain 2 (y2/e,z2,w2) dashed; right panel: amplitude of y1 against r
figure(3);clf;tl=tiledlayout(1,2,'TileSpacing','tight');
pax(1)=nexttile(tl,1);pax(2)=nexttile(tl,2);
rpo=arrayfun(@(p)p.parameter(in.r),brplt.point);
e_unit=@(k)double(1:ndim==k);
p_amp=@(p)max(e_unit(1)*dde_coll_eva(p,dde_coll_roots(p,e_unit(1),'diff',1)))/e;
amp_po=arrayfun(p_amp,brplt.point);
plot(pax(2),rpo,amp_po,'.-');
hold(pax(2),'on');
xlabel(pax(2),'r');ylabel(pax(2),'max y_1/e');
order=1:length(brplt.point);
if backwards
    order=fliplr(order);
end
pl=plot(pax(2),rpo(order(1)),amp_po(order(1)),'ko','MarkerFaceColor','k','MarkerSize',8);
scl=[1/e;1;1];
for i=order
    ptplot=brplt.point(i);
    hold(pax(1),'off')
    plot(pax(1),ptplot.mesh*ptplot.period,scl.*ptplot.profile([1,5,9],:),'.-');
    hold(pax(1),'on');
    plot(pax(1),ptplot.mesh*ptplot.period,scl.*ptplot.profile([2,6,10],:),'--','LineWidth',2);
    axis(pax(1),'tight');
    title(pax(1),sprintf('r=%g',ptplot.parameter(in.r)))
    pl.XData=ptplot.parameter(in.r);
    pl.YData=p_amp(ptplot);
    pause(0.1)
    drawnow
end
end