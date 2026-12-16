clear;
ddebiftool_path(fullfile('ddebiftool_snapshot'));
load('POs_using_dde_biftool_rescaled_system.mat')
%%
if ~exist('po13_24','var')
    load('POs_using_dde_biftool_rescaled_system.mat')%load('po13_24_results.mat')
end
%%
brplt=po13_24;
np=length(brplt.point);
if exist('pnunst13_24','var')
    nunst=pnunst13_24(:)';      % number of unstable Floquet multipliers
else
    nunst=zeros(1,np);
end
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