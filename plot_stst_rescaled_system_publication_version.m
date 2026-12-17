%% Bifurcation diagram of the equilibria in the (r,w_4)-plane, for the paper

clear
load('Equlibria_with__branching_off_rescale.mat')

%% Branches: {branch, #unstable eigenvalues, marker, size factor, legend entry}
brs={eq_y2_0,         nunst_st,          'o', 1,   '$E_0\;(1{=}2{=}3{=}4{=}0)$';
     eq_2340ref,      eq_2340tests,      'd', 1,   '$E_1\;(2{=}3{=}4{=}0)$';
     eq_12_340ref,    eq_12_340tests,    '^', 1,   '$E_{12}\;(12)(3{=}4{=}0)$';
     eq_13_240ref,    eq_13_240tests,    's', 1,   '$E_{13}\;(13)(2{=}4{=}0)$';
     eq_13_40br2ref,  eq_13_40tests,     'h', 1.3, '$E_{123}\;(13)(4{=}0)$';
     eq_13_24_br2ref, eq_13_24_br2tests, 'p', 1.6, '$E_{\mathbf{V}_d}\;(13)(24)$';
     eq_1234ref,      eq_1234tests,      'x', 1.2, '$E_{1234}\;(1234)$'};
nb=size(brs,1);
[rr,ww,nu]=deal(cell(1,nb));
for k=1:nb
    pts=brs{k,1}.point;
    rr{k}=arrayfun(@(p)p.parameter(in.r),pts);
    ww{k}=arrayfun(@(p)p.x(end),pts);                       % w_4
    ww{k}(~arrayfun(@(p)all(p.x(1:4)>-1e-10),pts))=NaN;     % hide points with y_i<0
    nu{k}=brs{k,2}(:)';                                     % #unstable eigenvalues
end

%% (13)(24): keep the half from E_13 to E_1234 (y1>=y2)
pts=eq_13_24_br2ref.point;
y1=arrayfun(@(p)p.x(1),pts);
y2=arrayfun(@(p)p.x(2),pts);
[~,ic]=min(abs(y1-y2));                 % r_c: the branch meets E_1234 (y1=y2)
keep=y1>=y2;
keep(ic)=true;
ww{6}(~keep)=NaN;
y2(isnan(ww{6}))=Inf;
[~,is]=min(y2);                         % r_s: the end on E_13 (y2=0)
pB=[rr{6}(is),ww{6}(is); rr{6}(ic),ww{6}(ic)];
fprintf('r_s=%.4f, r_c=%.4f\n',pB(:,1));
% Hopf point r_H: #unst jumps between 0 and 2
n6=nu{6};
d6=~isnan(ww{6});
iH=find(d6(1:end-1)&d6(2:end)&abs(diff(n6))==2&min(n6(1:end-1),n6(2:end))==0);
[~,k]=max(rr{6}(iH));
iH=iH(k);
if ~isempty(iH)
    pH=[rr{6}(iH),ww{6}(iH)];
    fprintf('r_H=%.4f\n',pH(1));
end

%% Bifurcation points: wherever the number of unstable eigenvalues changes
% bif rows: [r, w4, type, k]   type 1 = steady state (k zero eigenvalues),
%                              type 2 = Hopf (k pairs), type 3 = zero-Hopf
bif=zeros(0,4);
for k=1:nb
    x=rr{k}; y=ww{k}; n=nu{k}; pts=brs{k,1}.point;
    for i=find(diff(n)~=0 & ~isnan(y(1:end-1)) & ~isnan(y(2:end)))
        if isfield(pts,'stability') && ~isempty(pts(i).stability) && ~isempty(pts(i+1).stability)
            % count unstable real / complex eigenvalues on both sides
            cnt=@(l)[sum(real(l)>0 & abs(imag(l))<=1e-6*max(1,abs(l))), ...
                     sum(real(l)>0 & abs(imag(l))> 1e-6*max(1,abs(l)))];
            c1=cnt(pts(i).stability.l1); c2=cnt(pts(i+1).stability.l1);
            nre=abs(c2(1)-c1(1)); ncx=abs(c2(2)-c1(2));
        else                       % no eigenvalues stored: guess from the jump in #unst
            dn=abs(n(i+1)-n(i));
            if dn==2, nre=0; ncx=2; else, nre=dn; ncx=0; end
        end
        if nre>0 && ncx==0,     bif(end+1,:)=[mean(x(i:i+1)),mean(y(i:i+1)),1,nre];   %#ok<SAGROW>
        elseif nre==0 && ncx>0, bif(end+1,:)=[mean(x(i:i+1)),mean(y(i:i+1)),2,ncx/2]; %#ok<SAGROW>
        elseif nre>0 && ncx>0,  bif(end+1,:)=[mean(x(i:i+1)),mean(y(i:i+1)),3,nre];   %#ok<SAGROW>
        end
    end
end
bif=[bif; pB(1,:),1,1; pB(2,:),1,1];        % make sure r_s and r_c are included
% the same point is found on several branches: keep one, the most degenerate
[~,o]=sort(bif(:,4)+(bif(:,3)==3),'descend'); bif=bif(o,:);
tolr=0.02*(pB(2,1)-pB(1,1)); tolw=0.02*(pB(1,2)-pB(2,2));
keepb=true(size(bif,1),1);
for i=2:size(bif,1)
    if any(keepb(1:i-1) & abs(bif(1:i-1,1)-bif(i,1))<tolr & abs(bif(1:i-1,2)-bif(i,2))<tolw)
        keepb(i)=false;
    end
end
bif=bif(keepb,:);
disp('detected bifurcation points [r w4 type k]:'); disp(bif)

%% Settings
cst=[0.11 0.27 0.55];    % stable: dark blue
cun=0.72*[1 1 1];        % unstable line: light grey
cunm=0.55*[1 1 1];       % unstable marker edge
fs=9;            % font size
ms=30;           % marker area (pt^2)
dmark=0.6;       % distance between markers along a curve (cm)
show_nunst=true; % write the number of unstable eigenvalues on the grey segments
minseg=0.15;     % ... only on segments longer than this (fraction of the axes)
asz=[9.5 6.3; 4.3 6.3];                 % approximate size of panels (a) and (b) (cm)
dr=pB(2,1)-pB(1,1);
dw=pB(1,2)-pB(2,2);
lim={[0 3.5], [-0.035 0.9];                                                     % (a)
     [pB(1,1)-0.25*dr, pB(2,1)+0.25*dr], [pB(2,2)-0.6*dw, pB(1,2)+1.4*dw]};    % (b)
lbl={'(a)','(b)'};
% bifurcation-point categories: {name, colour}; all drawn as large filled circles
bcats={'fold',                          [0.93 0.69 0.13];   % 1 zero eigenvalue
       'double fold',                   [0.00 0.45 0.74];   % 2 zero eigenvalues
       'bif.\ with 4 zero eigenvalues', [0 0 0];            % 4 (or more) zero eigenvalues
       'Hopf',                          [0.85 0.15 0.15];
       'fold-Hopf',                     [0.47 0.67 0.19]};
bcat=zeros(size(bif,1),1);                     % 0 = not plotted
ss=bif(:,3)==1;
bcat(ss & bif(:,4)==1)=1;                      % fold
bcat(ss & bif(:,4)==2)=2;                      % double fold
bcat(ss & bif(:,4)>=4)=3;                      % 4 zero eigenvalues
bcat(bif(:,3)==2)=4;                           % Hopf
bcat(bif(:,3)==3)=5;                           % fold-Hopf
bms=8;                                         % marker size of bifurcation points

%% Plot
fig=figure(1500);clf
set(fig,'Units','centimeters','Position',[2 2 18 10.5],'Color','w');
tl=tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
ax=[nexttile(tl,1,[1 2]),nexttile(tl,3)];
for j=1:2
    hold(ax(j),'on');
    xl=lim{j,1}; yl=lim{j,2};
    for k=1:nb      % lines: grey everywhere, thick dark blue where stable
        ys=ww{k}; ys(nu{k}>0)=NaN;
        plot(ax(j),rr{k},ww{k},'-','Color',cun,'LineWidth',1);
        plot(ax(j),rr{k},ys,'-','Color',cst,'LineWidth',2.5);
    end
    for k=1:nb      % markers at equal distances along each curve
        x=rr{k}; y=ww{k}; n=nu{k};
        d=hypot(diff(x)/diff(xl)*asz(j,1),diff(y)/diff(yl)*asz(j,2));
        d(isnan(d))=0;
        s=[0,cumsum(d)];
        i=find(diff(floor(s/dmark+0.5)))+1;
        i=i(~isnan(y(i)));
        iu=i(n(i)>0); is_=i(n(i)==0);
        if brs{k,3}=='x'
            scatter(ax(j),x(iu),y(iu),brs{k,4}*ms,brs{k,3},'MarkerEdgeColor',cunm,'LineWidth',1);
            scatter(ax(j),x(is_),y(is_),brs{k,4}*ms,brs{k,3},'MarkerEdgeColor',cst,'LineWidth',1.2);
        else
            scatter(ax(j),x(iu),y(iu),brs{k,4}*ms,brs{k,3},'filled',...
                'MarkerFaceColor',cun,'MarkerEdgeColor',cunm,'LineWidth',0.4);
            scatter(ax(j),x(is_),y(is_),brs{k,4}*ms,brs{k,3},'filled',...
                'MarkerFaceColor',cst,'MarkerEdgeColor','k','LineWidth',0.4);
        end
        if show_nunst   % number of unstable eigenvalues, once per grey segment
            vis=~isnan(y)&x>=xl(1)&x<=xl(2)&y>=yl(1)&y<=yl(2);
            dd=[0,hypot(diff(x)/diff(xl),diff(y)/diff(yl))]; dd(isnan(dd))=0;
            sid=cumsum([true,diff(n)~=0|diff(vis)~=0]);
            for sg=unique(sid(vis))
                ii=find(sid==sg);
                if n(ii(1))>0 && sum(dd(ii(2:end)))>minseg
                    c=cumsum(dd(ii)); [~,m]=min(abs(c-0.4*c(end)));
                    text(ax(j),x(ii(m)),y(ii(m)),num2str(n(ii(1))),'Color',0.35*[1 1 1],...
                        'FontSize',fs-1,'Interpreter','latex','BackgroundColor','w','Margin',0.1,...
                        'HorizontalAlignment','center','VerticalAlignment','middle');
                end
            end
        end
    end
    % bifurcation points on top
    for t=1:size(bcats,1)
        b=bif(bcat==t,:);
        plot(ax(j),b(:,1),b(:,2),'o','MarkerFaceColor',bcats{t,2},'MarkerEdgeColor','k',...
            'MarkerSize',bms,'LineWidth',0.5,'LineStyle','none');
    end
    set(ax(j),'XLim',xl,'YLim',yl,'FontSize',fs,...
        'TickLabelInterpreter','latex','Box','on','TickDir','in','LineWidth',0.6,...
        'Layer','top','XMinorTick','on','YMinorTick','on');
    xlabel(ax(j),'$r$','Interpreter','latex');
    text(ax(j),0.03,0.97,lbl{j},'Units','normalized','Interpreter','latex',...
        'FontSize',fs,'VerticalAlignment','top');
end
ylabel(ax(1),'$w_4$','Interpreter','latex');
% names of the special points in panel (b)
ox=0.03*diff(lim{2,1});
oy=0.04*diff(lim{2,2});
text(ax(2),pB(1,1)-ox,pB(1,2)+oy,'$r_s$','Interpreter','latex','FontSize',fs,...
    'HorizontalAlignment','right','VerticalAlignment','bottom');
text(ax(2),pB(2,1)+ox,pB(2,2)-oy,'$r_c$','Interpreter','latex','FontSize',fs,...
    'HorizontalAlignment','left','VerticalAlignment','top');
if ~isempty(iH)
    text(ax(2),pH(1),pH(2)-2*oy,'$r_H$','Interpreter','latex','FontSize',fs,...
        'HorizontalAlignment','center','VerticalAlignment','top');
end

%% Legend: branches, stability, bifurcation types present
hl=gobjects(1,0); ltx={};
for k=1:nb
    hl(end+1)=plot(ax(1),NaN,NaN,brs{k,3},'Color','k','MarkerFaceColor','w',...
        'MarkerSize',6*sqrt(brs{k,4}),'LineStyle','none'); %#ok<SAGROW>
    ltx{end+1}=brs{k,5}; %#ok<SAGROW>
end
hl(end+1)=plot(ax(1),NaN,NaN,'-','Color',cst,'LineWidth',2.5); ltx{end+1}='stable';
hl(end+1)=plot(ax(1),NaN,NaN,'-','Color',cun,'LineWidth',1);   ltx{end+1}='unstable';
for t=1:size(bcats,1)
    if any(bcat==t)
        hl(end+1)=plot(ax(1),NaN,NaN,'o','MarkerFaceColor',bcats{t,2},'MarkerEdgeColor','k',...
            'MarkerSize',bms,'LineWidth',0.5,'LineStyle','none'); %#ok<SAGROW>
        ltx{end+1}=bcats{t,1}; %#ok<SAGROW>
    end
end
lg=legend(ax(1),hl,ltx,'Interpreter','latex','FontSize',fs,'NumColumns',4,'Box','off');
lg.Layout.Tile='north';

%% Export
%exportgraphics(fig,'stat_multistrain_r_w4.pdf','ContentType','vector');