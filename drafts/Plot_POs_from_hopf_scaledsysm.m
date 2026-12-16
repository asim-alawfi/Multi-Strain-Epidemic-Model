clear
%load('Equlibria_with__branching_off.mat')
%load('Equlibria_with__branching_off_rescale.mat')
load('POs_sol_from_Hopf_scaled_sysm.mat')
%%
alldim=ndim;
e=par(in.e);
brplt=po13_24;
figure(3);clf;tl=tiledlayout(1,2,'TileSpacing','tight');
pax(1)=nexttile(tl,1);pax(2)=nexttile(tl,2);
rpo=arrayfun(@(p)p.parameter(in.r),brplt.point);
e_unit=@(k)double(1:alldim==k);
p_amp=@(p)max(e_unit(1)*dde_coll_eva(p,dde_coll_roots(p,e_unit(1),'diff',1)));
amp_po=arrayfun(p_amp,brplt.point);
plot(pax(2),rpo,amp_po,'-');
hold(pax(2),'on');
pl=plot(pax(2),rpo(end),amp_po(end),'ko','MarkerFaceColor','k','MarkerSize',8);
for i=length(brplt.point):-40:1
    ptplot=brplt.point(i);
    hold(pax(1),'off')
    plot(pax(1),ptplot.mesh*ptplot.period,ptplot.profile([1,5,9],:)./[e;1;1],'-');
    hold(pax(1),'on');
    plot(pax(1),ptplot.mesh*ptplot.period,ptplot.profile([2,6,10],:)./[e;1;1],'-','LineWidth',2);
    axis(pax(1),'tight');
    title(pax(1),sprintf('r=%g',ptplot.parameter(in.r)))
    pl.XData=ptplot.parameter(in.r);
    pl.YData=p_amp(ptplot);
    pause(0.1)
    drawnow
end
%%
brplt=po13_24;
figure(33);clf;tl=tiledlayout(1,2,'TileSpacing','tight');
pax(3)=nexttile(tl,1);pax(4)=nexttile(tl,2);
rpo=arrayfun(@(p)p.parameter(in.r),brplt.point);
e_unit=@(k)double(1:alldim==k);
p_amp=@(p)max(e_unit(1)*dde_coll_eva(p,dde_coll_roots(p,e_unit(1),'diff',1)));
amp_po=arrayfun(p_amp,brplt.point);
plot(pax(4),rpo,amp_po,'-');
hold(pax(4),'on');
pl=plot(pax(4),rpo(end),amp_po(end),'ko','MarkerFaceColor','k','MarkerSize',8);
for i=length(brplt.point):-40:1
    ptplot=brplt.point(i);
    hold(pax(3),'off')
    plot(pax(3),ptplot.mesh*ptplot.period,ptplot.profile([1,5,9],:)./[e;1;1],'-');
    hold(pax(3),'on');
    %plot(pax(3),ptplot.mesh*ptplot.period,ptplot.profile([2,6,10],:)./[e;1;1],'-','LineWidth',2);
    axis(pax(3),'tight');
    title(pax(3),sprintf('r=%g',ptplot.parameter(in.r)))
    pl.XData=ptplot.parameter(in.r);
    pl.YData=p_amp(ptplot);
    pause(0.1)
    drawnow
end
%% both branches of periodic orbits in one diagram
rpo13=arrayfun(@(p)p.parameter(in.r),psol13.point);
amp13=arrayfun(p_amp,psol13.point);
figure(1);clf;hold on
plot(rpo13,amp13,'r.-','DisplayName','po(13)(24) from Hopf');
plot(rpo,amp_po,'ko-','MarkerFaceColor','k','MarkerSize',5,...
    'DisplayName','po(13)(24)_{1/2} from simulation');
xlabel('$r$','Interpreter','latex');
ylabel('$\max y_1$','Interpreter','latex');
legend('Location','best');
set(gca,'FontSize',12);
%%
% exportgraphics(figure(1),'bifdiagram_r.pdf','ContentType','vector')%% dormant phase of strain 1 along the branch of alternating orbits
%% dormant phase of strain 1, timed with the invasion exponent phi_1
g=par(in.gamma);
np=length(po13_24.point);
[rr,eT,ymin,ymin_phi,s_open,s_up,ierr]=deal(NaN(1,np));
tt=linspace(0,1,20001); tt(end)=[];
for i=1:np
    p=po13_24.point(i);
    r=p.parameter(in.r);
    xx=dde_coll_eva(p,tt);
    [~,imax]=max(xx(1,:));
    xx=circshift(xx,-(imax-1),2);                   % period starts at the peak of strain 1
    y1=xx(1,:)/e;
    phi1=r*(1-g*xx(9,:)-(1-g)*xx(5,:))-1;           % invasion exponent of strain 1
    thr=(1-1/r)/10;                                 % absent: y1/e below a/10
    idn=find(y1<thr,1,'first');                     % strain 1 disappears
    iup=find(y1<thr,1,'last')+1;                    % strain 1 is back
    if isempty(idn) || iup>numel(tt), continue, end
    I=p.period*cumtrapz(tt(idn:iup),phi1(idn:iup)); % = ln(y1(t)/y1(t_dn)) for an exact orbit
    iopen=idn+find(phi1(idn:iup-1)<0,1,'last');     % phi_1 turns positive for good
    rr(i)=r;
    eT(i)=e*p.period;
    ymin(i)=min(y1(idn:iup));                       % trough of the computed profile
    ymin_phi(i)=y1(idn)*exp(min(I));                % trough implied by z_1 and w_1
    ierr(i)=abs(I(end)-log(y1(iup)/y1(idn)));       % ~0 if the trough is resolved
    s_open(i)=eT(i)*(tt(iopen)-tt(idn));            % disappearance -> window opens
    s_up(i)=eT(i)*(tt(iup)-tt(iopen));              % window opens -> re-emergence
end
figure(7);clf
subplot(2,2,1);plot(rr,eT,'.-');xlabel('r');ylabel('e T')
subplot(2,2,2);semilogy(rr,ymin,'.-',rr,ymin_phi,'.-');xlabel('r');ylabel('min y_1/e')
legend('computed profile','from \int\phi_1 dt')
subplot(2,2,3);plot(rr,s_open,'.-',rr,s_up,'.-');xlabel('r');ylabel('slow time')
legend('disappearance \rightarrow window opens','window opens \rightarrow re-emergence')
subplot(2,2,4);semilogy(rr,ierr,'.-');xlabel('r');ylabel('identity error')
%%
%% Figures of selected periodic orbits for the paper
% Run after POs_dengue_from_eq.m, or load its results.
% Figure 1 (po_branch.pdf):   max y_1/e and e*T along the branch, with the
%                             three selected orbits marked (a), (b), (c)
% Figure 2 (po_profiles.pdf): the three orbits over one period;
%                             top row prevalences, bottom row immunities
if ~exist('po13_24','var')
    load('po13_24_results.mat')%load('POs_using_dde_biftool_rescaled_system.mat')%
end
%%
brplt=po13_24;
np=length(brplt.point);
if exist('pnunst13_24','var')
    nunst=pnunst13_24(:)';      % number of unstable Floquet multipliers
else
    nunst=zeros(1,np);
end
%%
fig_w=17;                       % figure width in cm (about 8.5 for one column)
fs=9;                           % font size
c1=[0 0.4470 0.7410];           % strains 1 and 3
c2=[0.8500 0.3250 0.0980];      % strains 2 and 4
cg=0.55*[1 1 1];
% branch data
rpo=arrayfun(@(p)p.parameter(in.r),brplt.point);
eTpo=arrayfun(@(p)p.period*p.parameter(in.e),brplt.point);
e_unit=@(k)double(1:alldim==k);
p_amp=@(p)max(e_unit(1)*dde_coll_eva(p,dde_coll_roots(p,e_unit(1),'diff',1)));
amp_po=arrayfun(p_amp,brplt.point)/e;
% choose three orbits: both ends of the branch and the one halfway in r
[~,i_lo]=min(rpo);
[~,i_hi]=max(rpo);
[~,i_mid]=min(abs(rpo-(rpo(i_lo)+rpo(i_hi))/2));
ind=[i_lo,i_mid,i_hi];
% to choose them yourself, give the values of r instead:
% r_pick=[3,6,10];
% ind=arrayfun(@(rp)find(abs(rpo-rp)==min(abs(rpo-rp)),1),r_pick);
lbl={'(a)','(b)','(c)'};
for j=1:3
    fprintf('%s r=%.4f  eT=%.4f  T=%.1f  max y1/e=%.4f  unstable multipliers=%d\n',...
        lbl{j},rpo(ind(j)),eTpo(ind(j)),eTpo(ind(j))/e,amp_po(ind(j)),nunst(ind(j)));
end
%% Figure 1: the branch, with the three orbits marked
fig1=figure(21);clf
set(fig1,'Units','centimeters','Position',[2 2 fig_w 6.5],'Color','w');
tl1=tiledlayout(fig1,1,2,'TileSpacing','compact','Padding','compact');
stb=nunst==0;
stb_ext=stb|[stb(2:end),false]|[false,stb(1:end-1)];     % so that the pieces join
uns_ext=~stb|[~stb(2:end),false]|[false,~stb(1:end-1)];
ydata={amp_po,eTpo};
ylab={'$\max y_1/e$','$e\,T$'};
for k=1:2
    ax=nexttile(tl1,k);hold(ax,'on');box(ax,'on');
    ys=ydata{k};
    y_s=ys; y_s(~stb_ext)=NaN;
    y_u=ys; y_u(~uns_ext)=NaN;
    plot(ax,rpo,y_s,'-','Color','k','LineWidth',1.2);      % stable orbits
    plot(ax,rpo,y_u,'--','Color','k','LineWidth',0.9);     % unstable orbits
    plot(ax,rpo(ind),ys(ind),'o','MarkerSize',5,'MarkerFaceColor','k','MarkerEdgeColor','k');
    for j=1:3
        text(ax,rpo(ind(j)),ys(ind(j)),['\,',lbl{j}],'Interpreter','latex',...
            'FontSize',fs,'VerticalAlignment','bottom','HorizontalAlignment','left');
    end
    set(ax,'FontSize',fs,'TickLabelInterpreter','latex','LineWidth',0.6,...
        'TickDir','in','XMinorTick','on','YMinorTick','on');
    xlim(ax,[floor(min(rpo)),ceil(max(rpo))]);
    xlabel(ax,'$r$','Interpreter','latex');
    ylabel(ax,ylab{k},'Interpreter','latex');
end
%% Figure 2: the three orbits over one period
fig2=figure(22);clf
set(fig2,'Units','centimeters','Position',[2 2 fig_w 9.5],'Color','w');
tl2=tiledlayout(fig2,2,3,'TileSpacing','compact','Padding','compact');
axs=gobjects(2,3);
tt=linspace(0,1,2001); tt(end)=[];
for j=1:3
    p=brplt.point(ind(j));
    r=p.parameter(in.r);
    xx=dde_coll_eva(p,tt);
    % start the period when strain 1 overtakes strain 2
    d=xx(1,:)-xx(2,:);
    i0=find(d(1:end-1)<0 & d(2:end)>=0,1);
    if ~isempty(i0)
        xx=circshift(xx,-i0,2);
    end
    a=1-1/r;                                   % equilibrium (13)(2=4=0): y/e=a
    % prevalences
    ax=nexttile(tl2,j);hold(ax,'on');box(ax,'on');
    plot(ax,[0 1],[a a],':','Color',cg,'LineWidth',0.8);
    plot(ax,tt,xx(1,:)/e,'-','Color',c1,'LineWidth',1.2);
    plot(ax,tt,xx(2,:)/e,'-','Color',c2,'LineWidth',1.2);
    ylim(ax,[0,1.1*max(xx(1,:)/e)]);
    set(ax,'XTickLabel',[]);
    title(ax,sprintf('%s $r=%.2f$, $eT=%.2f$',lbl{j},r,e*p.period),...
        'Interpreter','latex','FontSize',fs,'FontWeight','normal');
    if j==1
        ylabel(ax,'$y_i/e$','Interpreter','latex');
    end
    axs(1,j)=ax;
    % immunities: z solid, w dashed
    ax=nexttile(tl2,3+j);hold(ax,'on');box(ax,'on');
    plot(ax,tt,xx(5,:),'-','Color',c1,'LineWidth',1);
    plot(ax,tt,xx(9,:),'--','Color',c1,'LineWidth',1);
    plot(ax,tt,xx(6,:),'-','Color',c2,'LineWidth',1);
    plot(ax,tt,xx(10,:),'--','Color',c2,'LineWidth',1);
    ylim(ax,[0,1]);
    xlabel(ax,'$t/T$','Interpreter','latex');
    if j==1
        ylabel(ax,'$z_i,\ w_i$','Interpreter','latex');
    end
    axs(2,j)=ax;
end
set(axs,'FontSize',fs,'TickLabelInterpreter','latex','LineWidth',0.6,...
    'XLim',[0 1],'XTick',0:0.25:1,'TickDir','in');
% one legend above the panels: colour = strains, line style = variable
hl=gobjects(1,5);
hl(1)=plot(axs(1,1),NaN,NaN,'-','Color',c1,'LineWidth',1.2);
hl(2)=plot(axs(1,1),NaN,NaN,'-','Color',c2,'LineWidth',1.2);
hl(3)=plot(axs(1,1),NaN,NaN,'-','Color','k','LineWidth',1);
hl(4)=plot(axs(1,1),NaN,NaN,'--','Color','k','LineWidth',1);
hl(5)=plot(axs(1,1),NaN,NaN,':','Color',cg,'LineWidth',0.8);
lg=legend(axs(1,1),hl,{'strains $1,3$','strains $2,4$','$z_i$','$w_i$','$1-1/r$'},...
    'Interpreter','latex','FontSize',fs,'Orientation','horizontal','Box','off');
lg.Layout.Tile='north';
%% export (vector PDF for the paper, PNG for slides)
exportgraphics(fig1,'po_branch.pdf','ContentType','vector');
exportgraphics(fig1,'po_branch.png','Resolution',600);
exportgraphics(fig2,'po_profiles.pdf','ContentType','vector');
exportgraphics(fig2,'po_profiles.png','Resolution',600);