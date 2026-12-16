%% y1=y3 and y2=y4=0
y4veq0=dde_sys_cond_create('name','y4_veq0','reference',false,'fun',@(x)x,'args',{'v',4});
y4eq0=dde_sys_cond_create('name','y4_eq0','reference',false,'fun',@(x)x,'args',{'x',4});

%alleq0=dde_sys_cond_create('name','all_eq0','reference',false,'fun',@(x)x,'args',{'x',1:ndim});
cndv_13=permfix('stst','p13',nstrains,'v','perm',[1,3]);
cnd_13=permfix('stst','p13',nstrains,'x','perm',[1,3]);
%y2eq0=dde_sys_cond_create('name','y2_eq0','reference',false,'fun',@(x)x,'args',{'x',2});
%sbargs={'SetupFold.usercond',[alleq0,cndv_12_34,y2veq0],'SetupFold.initcond',[alleq0,cndv_12_34,y2veq0]};
%sbargs_13_24={'SetupFold.usercond',[alleq0,cnd_13_24],'SetupFold.initcond',[alleq0,cndv_13_24,y2veq0]};
sbargs_13={'SetupFold.usercond',[y4eq0,cnd_13],'SetupFold.initcond',[alleq0,y4eq0,cnd_13]};
[fun_eq13br2,eq_13br2,suc_13br2]=SetupStstFrom_fold(fun_eq13_24,eq_13_24ref,bifind_13_24(1),...
    'usercond',[cnd_13,cndv_13,y4eq0],'initcond',[cnd_13,cndv_13,y4eq0,alleq0],'outputfuncs',true,...
    'step',0.001,sbargs_13{:},'plot_measure',{@(p)p(end).parameter(in.r),@(p)p(end).x(end)},...
    'print_residual_info',true,parbd{:});
fprintf('Branch off from symmetry breaking, keeping (13)(24) symmetry\n');
eq_13br2.point(2).x(1:4,:)
figure(1600)
hold on
hold on
eq_13br2=br_contn(fun_eq13br2,eq_13br2,3);

eq_13br2.point(2).x(1:4,:)
%
figure(1600)
hold on
xpar_13br2=arrayfun(@(x)x.parameter(in.r),eq_13br2.point);
ypar_13br2=arrayfun(@(p)sum(p.x(end-3:end)),eq_13br2.point);