clear
load('hopf_case.mat')

pt=eq_1234ref.point(bifind_1234(4));
%
opts = odeset('RelTol',1e-12,'AbsTol',1e-12,'Events',@(t,x)event_cross_poincare(x,5,0.93,1));
Fode45=@(t,X)funcs.wrap_rhs(X,pt.parameter);
rng(1)
simulode45=ode45(Fode45,[0,20000],pt.x+0.1*rand(length(pt.x),1),opts);
%
figure(9)
clf
plot(simulode45.x,simulode45.y(5:8,:),'LineWidth',2)
%%
figure(9)
clf
plot(simulode45.x,simulode45.y(1:4,:),'LineWidth',2)
%%
cnd_13_24=[permfix('stst','p13',nstrains,'x','perm',[1,3]),...
           permfix('stst','p24',nstrains,'x','perm',[2,4])];
par0=pt.parameter;
alldim=size(simulode45.y,1);
[funcspo,po13_24,suc]=correct_ini_ode45sol(funcs,simulode45,in.r,par0,...
    'corpar',in.r,'matrix','sparse',parbd_h{:},'step',1e0,...
    'degree',5,'intervals',200,'print_residual_info',true,...
    'use_tangent',true,'minimal_angle',0,'steplength_minimum',1e-3,...
     'extracolumns','auto','usercond',cnd_13_24,'outputfuncs',true,...
    'max_number_of_eigenvalues',alldim,'eigmatrix','sparse',...
    'plot_measure',{@(p)p.parameter(in.r),@(p)max(p.profile(9,:))},...
    'stops',{@(p)p(end).period*p(end).parameter(in.e)>100|p(end).period<=0});
%%
figure(2);
clf
[po13_24,suc]=br_contn(funcspo,po13_24,5);
po13_24=br_rvers(po13_24);
%
po13_24=br_contn(funcspo,po13_24,5);
%%
[po13_24,pnunst13_24]=br_stabl(funcs,po13_24,'recompute',true);
%%
brplt=po13_24;
figure(3);clf;tl=tiledlayout(1,2,'TileSpacing','tight');
pax(1)=nexttile(tl,1);pax(2)=nexttile(tl,2);
rpo=arrayfun(@(p)p.parameter(in.r),brplt.point);
e_unit=@(k)double(1:alldim==k);
p_amp=@(p)max(e_unit(1)*dde_coll_eva(p,dde_coll_roots(p,e_unit(1),'diff',1)));
amp_po=arrayfun(p_amp,brplt.point);
plot(pax(2),rpo,amp_po,'.-');
hold(pax(2),'on');
pl=plot(pax(2),rpo(end),amp_po(end),'ko','MarkerFaceColor','k','MarkerSize',8);
for i=length(brplt.point):-1:1
    ptplot=brplt.point(i);
    hold(pax(1),'off')
    plot(pax(1),ptplot.mesh*ptplot.period,ptplot.profile([1,5,9],:),'.-');
    hold(pax(1),'on');
    plot(pax(1),ptplot.mesh*ptplot.period,ptplot.profile([2,6,10],:),'--','LineWidth',2);
    axis(pax(1),'tight');
    title(pax(1),sprintf('r=%g',ptplot.parameter(in.r)))
    pl.XData=ptplot.parameter(in.r);
    pl.YData=p_amp(ptplot);
    pause(0.1)
    drawnow
end
%%
closest = @(p) p.stability.l0(find(abs(real(p.stability.l0))==min(abs(real(p.stability.l0))),1));
% ternary = @(c,a,b) subsref({b,a},struct('type','{}','subs',{{c+1}}));
% report = @(name,br,tests,ind) arrayfun(@(i) fprintf(...
%     '%-10s r = %8.5f   nunst %d -> %d   %-8s Im(lambda) = %9.2e   y>=0: %d\n', ...
%     name, br.point(i).parameter(in.r), tests(max(i-1,1)), tests(min(i+1,end)), ...
%     ternary(abs(imag(closest(br.point(i))))>1e-8,'Hopf','BP'), ...
%     abs(imag(closest(br.point(i)))), all(br.point(i).x(1:4)>=-1e-10)), ind);
% 
% 
% report('(1234)',   eq_1234ref,       eq_1234tests,       bifind_1234);
% report('(13)(24)', eq_13_24_br2ref,  eq_13_24_br2tests,  bifind_13_24);