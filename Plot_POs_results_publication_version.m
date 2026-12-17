%% Periodic orbits po(13)(24) of the multi-strain model
% Notation as in Section 2.2:  Y_i = epsilon*y_i  (original prevalences, order epsilon),
% time in units of the infectious period. The stored profiles (rows 1-4) are Y_i.
clear
ddebiftool_path(fullfile('ddebiftool_snapshot'));
addpath(fullfile(pwd,'elarge'),'-end');
format compact
format short g
load('po13_24_resultsv2.mat')
brplt=po13_24;
np=length(brplt.point);
e=par(in.e);
sc=1e3;                         % plot Y_i in units of 10^-3

%% branch data
rpo  =arrayfun(@(x)x.parameter(in.r),brplt.point);
Tpo  =arrayfun(@(x)x.period,brplt.point);
Ymx1 =arrayfun(@(x)max(x.profile(1,:)),brplt.point);   % max Y_1 = epsilon*max y_1
nunst=pnunst13_24(:)';                                  % number of unstable Floquet multipliers

%% quick look: animate the orbits along the branch
figure(3);clf;tl=tiledlayout(1,2,'TileSpacing','tight');
pax(1)=nexttile(tl,1);pax(2)=nexttile(tl,2);
plot(pax(2),rpo,Ymx1,'-');hold(pax(2),'on');
pl=plot(pax(2),rpo(end),Ymx1(end),'ko','MarkerFaceColor','k','MarkerSize',8);
for i=np:-5:1
    p=brplt.point(i);
    hold(pax(1),'off')
    plot(pax(1),p.mesh*p.period,p.profile([1,5,9],:),'-');
    hold(pax(1),'on');
    plot(pax(1),p.mesh*p.period,p.profile([2,6,10],:),'-','LineWidth',2);
    axis(pax(1),'tight');
    title(pax(1),sprintf('r=%g',rpo(i)))
    pl.XData=rpo(i); pl.YData=Ymx1(i);
    drawnow; pause(0.1)
end

%% settings for the paper figures
fig_w=17;                       % figure width in cm (about 8.5 for one column)
fs=9;                           % font size
c1=[0 0.4470 0.7410];           % strains 1 and 3
c2=[0.8500 0.3250 0.0980];      % strains 2 and 4
cg=0.55*[1 1 1];

% three orbits: lower end of the branch, r=2.5, r=5
[~,i1]=min(rpo);
[~,i2]=min(abs(rpo-2.5));
[~,i3]=min(abs(rpo-5));
ind=[i1,i2,i3];
lbl={'(a)','(b)','(c)'};
for j=1:3
    fprintf('%s r=%.4f  T=%.4f  max Y1=%.4e  unstable multipliers=%d\n',...
        lbl{j},rpo(ind(j)),Tpo(ind(j)),Ymx1(ind(j)),nunst(ind(j)));
end

%% Figure 1: max Y_1 and T along the branch, three orbits marked
fig1=figure(21);clf
set(fig1,'Units','centimeters','Position',[2 2 fig_w 6.5],'Color','w');
tl1=tiledlayout(fig1,1,2,'TileSpacing','compact','Padding','compact');
stb=nunst==0;
ydata={sc*Ymx1,Tpo};
ylab={'$\max Y_1=\epsilon\max y_1\ (\times 10^{-3})$','$T$'};
for k=1:2
    ax=nexttile(tl1,k);hold(ax,'on');box(ax,'on');
    ys=ydata{k};
    plot(ax,rpo(stb),ys(stb),'k.','MarkerSize',6);     % stable orbits
    plot(ax,rpo(~stb),ys(~stb),'kx','MarkerSize',4);   % unstable orbits
    plot(ax,rpo(ind),ys(ind),'o','MarkerSize',5,'MarkerFaceColor','k','MarkerEdgeColor','k');
    text(ax,rpo(ind),ys(ind),strcat('\,',lbl),'Interpreter','latex',...
        'FontSize',fs,'VerticalAlignment','bottom');
    set(ax,'FontSize',fs,'TickLabelInterpreter','latex');
    xlabel(ax,'$r$','Interpreter','latex');
    ylabel(ax,ylab{k},'Interpreter','latex');
end

%% Figure 2: the three orbits over one period
fig2=figure(22);clf
set(fig2,'Units','centimeters','Position',[2 2 fig_w 9.5],'Color','w');
tl2=tiledlayout(fig2,2,3,'TileSpacing','compact','Padding','compact');
axs=gobjects(2,3);
for j=1:3
    p=brplt.point(ind(j));
    t=p.mesh;  y=p.profile;
    r=rpo(ind(j));
    Ystar=e*(1-1/r);             % endemic prevalence Y* = epsilon(1-1/r)
    % prevalences Y_i
    ax=nexttile(tl2,j);hold(ax,'on');box(ax,'on');
    plot(ax,[0 1],sc*[Ystar Ystar],':','Color',cg,'LineWidth',0.8);
    plot(ax,t,sc*y(1,:),'-','Color',c1,'LineWidth',1.2);
    plot(ax,t,sc*y(2,:),'-','Color',c2,'LineWidth',1.2);
    ylim(ax,[0,1.1*sc*max(y(1,:))]);
    set(ax,'XTickLabel',[]);
    title(ax,sprintf('%s $r=%.2f$, $T=%.0f$',lbl{j},r,p.period),...
        'Interpreter','latex','FontSize',fs,'FontWeight','normal');
    if j==1, ylabel(ax,'$Y_i\ (\times 10^{-3})$','Interpreter','latex'); end
    axs(1,j)=ax;
    % immunities: z solid, w dashed
    ax=nexttile(tl2,3+j);hold(ax,'on');box(ax,'on');
    plot(ax,t,y(5,:),'-',t,y(9,:),'--','Color',c1,'LineWidth',1);
    plot(ax,t,y(6,:),'-',t,y(10,:),'--','Color',c2,'LineWidth',1);
    ylim(ax,[0,1]);
    xlabel(ax,'$t/T$','Interpreter','latex');
    if j==1, ylabel(ax,'$z_i,\ w_i$','Interpreter','latex'); end
    axs(2,j)=ax;
end
set(axs,'FontSize',fs,'TickLabelInterpreter','latex','XLim',[0 1],'XTick',0:0.25:1);

% one legend above the panels: colour = strains, line style = variable
hl=gobjects(1,5);
hl(1)=plot(axs(1,1),NaN,NaN,'-','Color',c1,'LineWidth',1.2);
hl(2)=plot(axs(1,1),NaN,NaN,'-','Color',c2,'LineWidth',1.2);
hl(3)=plot(axs(1,1),NaN,NaN,'-','Color','k','LineWidth',1);
hl(4)=plot(axs(1,1),NaN,NaN,'--','Color','k','LineWidth',1);
hl(5)=plot(axs(1,1),NaN,NaN,':','Color',cg,'LineWidth',0.8);
lg=legend(axs(1,1),hl,{'strains $1,3$','strains $2,4$','$z_i$','$w_i$','$Y^*=\epsilon(1-1/r)$'},...
    'Interpreter','latex','FontSize',fs,'Orientation','horizontal','Box','off');
lg.Layout.Tile='north';

%% export
% exportgraphics(fig1,'one_parameter_cont_POs.pdf','ContentType','vector');
%  exportgraphics(fig2,'POs_profiles_at_r_values.pdf','ContentType','vector');

%% Table 2: dormant phases of the orbits (a)-(c)
g=par(in.gamma);
tab=zeros(8,3);
for j=1:3
    p=brplt.point(ind(j));
    T=p.period;  r=rpo(ind(j));
    Ystar=e*(1-1/r);  thr=Ystar/10;
    % two periods, so that a dormant phase cannot be cut by the end of the period
    t2 =[p.mesh*T, T+p.mesh(2:end)*T];
    Y2 =[p.profile(2,:),  p.profile(2,2:end)];                      % Y_2
    ph2=r*(1-g*p.profile(10,:)-(1-g)*p.profile(6,:))-1;              % phi_2 (rows 6, 10 are z_2, w_2)
    ph2=[ph2, ph2(2:end)];
    tf =linspace(0,2*T,40001);
    Yf =interp1(t2,Y2, tf,'pchip');
    phf=interp1(t2,ph2,tf,'pchip');
    below=Yf<thr;
    kdn=find(~below(1:end-1) & below(2:end),1);                      % Y_2 goes below Y*/10
    kup=kdn+find(below(kdn+1:end-1) & ~below(2+kdn:end),1);          % and comes back above it
    kop=kdn+find(phf(kdn+1:end)>0,1);                                % phi_2 changes sign: window opens
    tdn=tf(kdn);  tup=tf(kup);  top=tf(kop);
    depth=trapz(tf(kdn:kop),phf(kdn:kop))/log(10);                   % log10(Ymin/(Y*/10))
    tab(:,j)=[r; T; tup-tdn; top-tdn; tup-top; (tup-tdn)/T; depth; log10(thr)+depth];
    chk(j)=trapz(tf(kdn:kup),phf(kdn:kup));                          % should be close to 0
end
rowname={'r','T','dormant time t_D','  time for immunity to decay','  time to recover from the trough',...
    't_D/T','depth of the trough (decades)','log10 min Y_1'};
fprintf('\n%-34s %10s %10s %10s\n','',lbl{:});
for k=1:8
    fprintf('%-34s %10.4g %10.4g %10.4g\n',rowname{k},tab(k,:));
end
fprintf('%-34s %10.2g %10.2g %10.2g\n','int phi_2 over t_D (should be ~0)',chk);