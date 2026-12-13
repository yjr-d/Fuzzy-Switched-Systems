clear; close all; clc;

%% ==================== 1. 系统参数定义 ====================
% 子系统1的规则1-1
A11 = [-4 3;3 -1];
B11 = [1.13;4];
C11 = [5.6 0;0 5.36];
D11 = [1;1];

% 子系统1的规则1-2
A12 =[-3 4;2 -2];
B12 = [1.14;2.2];
C12 = [5.6 0;0 5.36];
D12 = [1;1];
3
% 子系统2的规则2-1
A21 = [-4 3;3 -2];
B21 = [1;2.2];
C21 = [5.6 0;0 5.36];
D21 = [1;1];

% 子系统2的规则2-2
A22 = [-4.5 3.3;2 -2];
B22 =  [1;2.4];
C22 = [5.6 0;0 5.36];
D22 = [1;1];

% 扰动参数
V11 = [50 5];
V12 = [50 5];
V21 = [50 5];
V22 = [50 5];

% 扰动系统矩阵（频率 2 rad/s，周期约3.14秒）
W1 = [0 2; -2 0];
W2 = [0 -2; 2 0];

% 辅助零矩阵
o1 = zeros(11, 2);
o3 = zeros(2, 2);
o4 = zeros(2, 11);

%% ==================== 2. 故障模型参数 ====================
%% ==================== 2. 故障模型参数定义 ====================

T_fault = 70;                  % 故障周期
w0 = 2*pi/T_fault;
N_harmonic = 5;                % 原系统采用的傅里叶阶数
dt = 0.002;

A_fault = 1;                   % 故障幅值，保持原信号幅值范围0~1
D_fault = 0.5;                 % 占空比：每周期前50%时间发生故障

% 一个周期内的时间序列，避免重复采样周期终点
t1 = 0:dt:T_fault-dt;

% 完整仿真时间
t_plot = 0:dt:650;

% 真实周期矩形间歇故障
f1 = A_fault * double(mod(t1,T_fault) < D_fault*T_fault);
f_plot = A_fault * double(mod(t_plot,T_fault) < D_fault*T_fault);

dim_f = 1 + 2*N_harmonic;
S = zeros(dim_f,dim_f);
PQ = zeros(1,dim_f);

PQ(1) = 1;

for k = 1:N_harmonic
    idx = 2*k:2*k+1;
    S(idx,idx) = [0,-k*w0;k*w0,0];
    PQ(idx(1)) = 1;
end

% 计算原系统N=5时的傅里叶初始状态
Phi = zeros(length(t1),dim_f);

for i = 1:length(t1)
    Phi(i,:) = PQ*expm(S*t1(i));
end

z0_hat = (Phi'*Phi)\(Phi'*f1(:));

dim_f = 1 + 2*N_harmonic;
S = zeros(dim_f, dim_f);
PQ = zeros(1, dim_f);

PQ(1) = 1;
for k = 1:N_harmonic
    idx = 2*k : 2*k+1;
    S(idx, idx) = [0, -k*w0; k*w0, 0];
    PQ(idx(1)) = 1;
end

Phi = zeros(length(t1), dim_f);
for i = 1:length(t1)
    Phi(i, :) = PQ * expm(S * t1(i));
end
z0_hat = (Phi' * Phi) \ (Phi' * f1(:));
%% ==================== 第一个图：傅里叶故障重构对比 ====================

% 只展示一个周期，便于观察故障跳变位置
t_fig = 0:dt:T_fault-dt;

% 真实矩形间歇故障
f_real_fig = A_fault * double(mod(t_fig,T_fault) ...
                         < D_fault*T_fault);

% 比较的傅里叶截断阶数
N_set = [3,5,10];

% 储存不同阶数的重构结果
f_fourier = zeros(length(N_set),length(t_fig));

for ii = 1:length(N_set)

    N = N_set(ii);

    % 傅里叶基函数矩阵
    Phi_N = ones(length(t_fig),1);

    for k = 1:N
        Phi_N = [Phi_N, ...
                 cos(k*w0*t_fig(:)), ...
                 sin(k*w0*t_fig(:))];
    end

    % 最小二乘计算傅里叶系数
    coeff_N = Phi_N \ f_real_fig(:);

    % 傅里叶重构
    f_fourier(ii,:) = (Phi_N*coeff_N)';
end

% Lanczos窗：对N=5的傅里叶系数加权
N = 5;

Phi_5 = ones(length(t_fig),1);

for k = 1:N
    Phi_5 = [Phi_5, ...
             cos(k*w0*t_fig(:)), ...
             sin(k*w0*t_fig(:))];
end

coeff_5 = Phi_5 \ f_real_fig(:);

% Lanczos窗权重
coeff_L = coeff_5;

for k = 1:N
    lanczos_weight = sinc(k/(N+1));

    coeff_L(2*k)   = lanczos_weight*coeff_5(2*k);
    coeff_L(2*k+1) = lanczos_weight*coeff_5(2*k+1);
end

f_lanczos = (Phi_5*coeff_L)';

% 绘图
figure('Color','w','Position',[200 200 850 430]);

plot(t_fig,f_real_fig,'k','LineWidth',1.8);
hold on;

plot(t_fig,f_fourier(1,:),'b--','LineWidth',1.2);
plot(t_fig,f_fourier(2,:),'r-.','LineWidth',1.2);
plot(t_fig,f_fourier(3,:),'Color',[0.1 0.6 0.2], ...
     'LineStyle','--','LineWidth',1.2);

plot(t_fig,f_lanczos,'m','LineWidth',1.5);

xlabel('Time (s)');
ylabel('Fault amplitude');

legend('Actual fault', ...
       'Fourier approximation (N=3)', ...
       'Fourier approximation (N=5)', ...
       'Fourier approximation (N=10)', ...
       'Lanczos-windowed approximation (N=5)', ...
       'Location','best');

title('Fourier Reconstruction of Periodic Intermittent Faults');

grid on;
box on;
xlim([0 T_fault]);
ylim([-0.3 1.3]);

set(gca,'FontName','Times New Roman','FontSize',11);

%% ==================== 3. 生成真实故障和扰动状态 ====================
t_total = 600;                          % 总仿真时间600秒
t_vec = 0:dt:t_total;
Ntot = length(t_vec);

% 生成真实故障状态
z_true = zeros(dim_f, Ntot);
z_true(:,1) = z0_hat;
for i = 1:Ntot-1
    z_true(:, i+1) = expm(S * dt) * z_true(:, i);
end
f_true = PQ * z_true;

% ========== 扰动状态（将用显式欧拉更新） ==========
dim_xi = 2;
xi_true = zeros(dim_xi, Ntot);
xi_true(:,1) = [0.5; -1];

fprintf('扰动状态已初始化，初值: [%.4f, %.4f]\n', xi_true(1,1), xi_true(2,1));

%% ==================== 4. 辅助矩阵计算 ====================
S11 = D11 * PQ;
S12 = D12 * PQ;
F11 = D11 * V11;
F12 = D12 * V12;
Gg11 = B11 * PQ;
Gg12 = B12 * PQ;
E11 = B11 * V11;
E12 = B12 * V12;

S21 = D21 * PQ;
S22 = D22 * PQ;
F21 = D21 * V21;
F22 = D22 * V22;
Gg21 = B21 * PQ;
Gg22 = B22 * PQ;
E21 = B21 * V21;
E22 = B22 * V22;

%% ==================== 5. 构造扩展矩阵 ====================
H11 = [A11, Gg11, E11; o1, S, o1; o3, o4, W1];
H12 = [A12, Gg12, E12; o1, S, o1; o3, o4, W1];
H21 = [A21, Gg21, E21; o1, S, o1; o3, o4, W2];
H22 = [A22, Gg22, E22; o1, S, o1; o3, o4, W2];

J11 = [C11, S11, F11];
J12 = [C12, S12, F12];
J21 = [C21, S21, F21];
J22 = [C22, S22, F22];

n_eta = size(H11, 1);

%% ==================== 6. 隶属度函数定义 ====================
z = sin(pi * t_vec);

mu11_raw = exp(-(z - 1).^2 / 0.8);
mu12_raw = exp(-(z + 1).^2 / 0.8);
sum_mu1 = mu11_raw + mu12_raw + 1e-12;
mu11 = mu11_raw ./ sum_mu1;
mu12 = mu12_raw ./ sum_mu1;

mu21_raw = exp(-(z - 0.8).^2 / 0.7);
mu22_raw = exp(-(z + 0.8).^2 / 0.7);
sum_mu2 = mu21_raw + mu22_raw + 1e-12;
mu21 = mu21_raw ./ sum_mu2;
mu22 = mu22_raw ./ sum_mu2;

%% ==================== 7. 控制器增益 ====================
fprintf('\n=== 开始控制器增益LMI求解 ===\n');

% 可控性检查
fprintf('\n可控性检查:\n');
if rank(ctrb(A11, B11)) < 2
    error('规则1-1不可控！');
else
    fprintf('✓ 规则1-1可控\n');
end
if rank(ctrb(A12, B12)) < 2
    error('规则1-2不可控！');
else
    fprintf('✓ 规则1-2可控\n');
end
if rank(ctrb(A21, B21)) < 2
    error('规则2-1不可控！');
else
    fprintf('✓ 规则2-1可控\n');
end
if rank(ctrb(A22, B22)) < 2
    error('规则2-2不可控！');
else
    fprintf('✓ 规则2-2可控\n');
end

alpha = 0.5;  % 衰减率

% 子系统1规则1-1
setlmis([]);
P11 = lmivar(1, [2 1]);
W11 = lmivar(2, [1 2]);

lmiterm([1 1 1 P11], A11, 1, 's');
lmiterm([1 1 1 W11], B11, 1, 's');
lmiterm([1 1 1 P11], alpha, 1);
lmiterm([-2 1 1 P11], 1, 1);

lmisys = getlmis;
[tmin1, xfeas1] = feasp(lmisys);

if tmin1 < 0
    P11_mat = dec2mat(lmisys, xfeas1, P11);
    W11_mat = dec2mat(lmisys, xfeas1, W11);
    K11 = W11_mat / P11_mat;
    fprintf('K11 = [%.4f, %.4f]\n', K11(1,1), K11(1,2));
else
    error('规则1-1 LMI失败，tmin = %.4e', tmin1);
end

% 子系统1规则1-2
setlmis([]);
P12 = lmivar(1, [2 1]);
W12 = lmivar(2, [1 2]);

lmiterm([1 1 1 P12], A12, 1, 's');
lmiterm([1 1 1 W12], B12, 1, 's');
lmiterm([1 1 1 P12], alpha, 1);
lmiterm([-2 1 1 P12], 1, 1);

lmisys = getlmis;
[tmin2, xfeas2] = feasp(lmisys);

if tmin2 < 0
    P12_mat = dec2mat(lmisys, xfeas2, P12);
    W12_mat = dec2mat(lmisys, xfeas2, W12);
    K12 = W12_mat / P12_mat;
    fprintf('K12 = [%.4f, %.4f]\n', K12(1,1), K12(1,2));
else
    error('规则1-2 LMI失败，tmin = %.4e', tmin2);
end

% 子系统2规则2-1
setlmis([]);
P21 = lmivar(1, [2 1]);
W21 = lmivar(2, [1 2]);

lmiterm([1 1 1 P21], A21, 1, 's');
lmiterm([1 1 1 W21], B21, 1, 's');
lmiterm([1 1 1 P21], alpha, 1);
lmiterm([-2 1 1 P21], 1, 1);

lmisys = getlmis;
[tmin3, xfeas3] = feasp(lmisys);

if tmin3 < 0
    P21_mat = dec2mat(lmisys, xfeas3, P21);
    W21_mat = dec2mat(lmisys, xfeas3, W21);
    K21 = W21_mat / P21_mat;
    fprintf('K21 = [%.4f, %.4f]\n', K21(1,1), K21(1,2));
else
    error('规则2-1 LMI失败，tmin = %.4e', tmin3);
end

% 子系统2规则2-2
setlmis([]);
P22 = lmivar(1, [2 1]);
W22 = lmivar(2, [1 2]);

lmiterm([1 1 1 P22], A22, 1, 's');
lmiterm([1 1 1 W22], B22, 1, 's');
lmiterm([1 1 1 P22], alpha, 1);
lmiterm([-2 1 1 P22], 1, 1);

lmisys = getlmis;
[tmin4, xfeas4] = feasp(lmisys);

if tmin4 < 0
    P22_mat = dec2mat(lmisys, xfeas4, P22);
    W22_mat = dec2mat(lmisys, xfeas4, W22);
    K22 = W22_mat / P22_mat;
    fprintf('K22 = [%.4f, %.4f]\n', K22(1,1), K22(1,2));
else
    error('规则2-2 LMI失败，tmin = %.4e', tmin4);
end

fprintf('\n✅ 所有控制器增益设计成功！\n');

%% ==================== 8. 观测器LMI设计 ====================
fprintf('\n=== 开始观测器LMI求解（四个增益） ===\n');

n_eta = size(H11, 1);

% 参数扫描
gamma_values = [0.0001, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02];
best_tmin = inf;
best_gamma = 0.001;
best_L11 = []; best_L12 = []; best_L21 = []; best_L22 = [];

for gamma_test = gamma_values
    setlmis([]);
    
    [Q11, ~, ~] = lmivar(1, [n_eta 1]);
    [Q12, ~, ~] = lmivar(1, [n_eta 1]);
    [Q21, ~, ~] = lmivar(1, [n_eta 1]);
    [Q22, ~, ~] = lmivar(1, [n_eta 1]);
    [Y11, ~, ~] = lmivar(2, [n_eta 2]);
    [Y12, ~, ~] = lmivar(2, [n_eta 2]);
    [Y21, ~, ~] = lmivar(2, [n_eta 2]);
    [Y22, ~, ~] = lmivar(2, [n_eta 2]);
    
    [eps1, ~, ~] = lmivar(1, [1 1]);
    epsilon = 0.5;
    
    % 条件1-8（与原来相同）
    lmiterm([1 1 1 Q11], H11', 1, 's');
    lmiterm([1 1 1 Y11], -1, J11, 's');
    lmiterm([1 1 1 0], gamma_test*eye(n_eta));
    lmiterm([1 1 1 eps1], epsilon, 1);
    lmiterm([1 1 2 Q11], H11, 1);
    lmiterm([1 1 2 Y11], -1, J11);
    lmiterm([1 2 2 0], -eye(n_eta));
    
    lmiterm([2 1 1 Q11], H11', 1, 's');
    lmiterm([2 1 1 Y11], -1, J12, 's');
    lmiterm([2 1 1 0], gamma_test*eye(n_eta));
    lmiterm([2 1 1 eps1], epsilon, 1);
    lmiterm([2 1 2 Q11], H11, 1);
    lmiterm([2 1 2 Y11], -1, J12);
    lmiterm([2 2 2 0], -eye(n_eta));
    
    lmiterm([3 1 1 Q12], H12', 1, 's');
    lmiterm([3 1 1 Y12], -1, J11, 's');
    lmiterm([3 1 1 0], gamma_test*eye(n_eta));
    lmiterm([3 1 1 eps1], epsilon, 1);
    lmiterm([3 1 2 Q12], H12, 1);
    lmiterm([3 1 2 Y12], -1, J11);
    lmiterm([3 2 2 0], -eye(n_eta));
    
    lmiterm([4 1 1 Q12], H12', 1, 's');
    lmiterm([4 1 1 Y12], -1, J12, 's');
    lmiterm([4 1 1 0], gamma_test*eye(n_eta));
    lmiterm([4 1 1 eps1], epsilon, 1);
    lmiterm([4 1 2 Q12], H12, 1);
    lmiterm([4 1 2 Y12], -1, J12);
    lmiterm([4 2 2 0], -eye(n_eta));
    
    lmiterm([5 1 1 Q21], H21', 1, 's');
    lmiterm([5 1 1 Y21], -1, J21, 's');
    lmiterm([5 1 1 0], gamma_test*eye(n_eta));
    lmiterm([5 1 1 eps1], epsilon, 1);
    lmiterm([5 1 2 Q21], H21, 1);
    lmiterm([5 1 2 Y21], -1, J21);
    lmiterm([5 2 2 0], -eye(n_eta));
    
    lmiterm([6 1 1 Q21], H21', 1, 's');
    lmiterm([6 1 1 Y21], -1, J22, 's');
    lmiterm([6 1 1 0], gamma_test*eye(n_eta));
    lmiterm([6 1 1 eps1], epsilon, 1);
    lmiterm([6 1 2 Q21], H21, 1);
    lmiterm([6 1 2 Y21], -1, J22);
    lmiterm([6 2 2 0], -eye(n_eta));
    
    lmiterm([7 1 1 Q22], H22', 1, 's');
    lmiterm([7 1 1 Y22], -1, J21, 's');
    lmiterm([7 1 1 0], gamma_test*eye(n_eta));
    lmiterm([7 1 1 eps1], epsilon, 1);
    lmiterm([7 1 2 Q22], H22, 1);
    lmiterm([7 1 2 Y22], -1, J21);
    lmiterm([7 2 2 0], -eye(n_eta));
    
    lmiterm([8 1 1 Q22], H22', 1, 's');
    lmiterm([8 1 1 Y22], -1, J22, 's');
    lmiterm([8 1 1 0], gamma_test*eye(n_eta));
    lmiterm([8 1 1 eps1], epsilon, 1);
    lmiterm([8 1 2 Q22], H22, 1);
    lmiterm([8 1 2 Y22], -1, J22);
    lmiterm([8 2 2 0], -eye(n_eta));
    
    lmiterm([-9 1 1 Q11], 1, 1);
    lmiterm([-10 1 1 Q12], 1, 1);
    lmiterm([-11 1 1 Q21], 1, 1);
    lmiterm([-12 1 1 Q22], 1, 1);
    lmiterm([-13 1 1 eps1], 1, 1);
    
    lmisys = getlmis;
    [tmin_test, xfeas_test] = feasp(lmisys);
    
    fprintf('gamma = %.4f, tmin = %.4e\n', gamma_test, tmin_test);
    
    if tmin_test < 0 && tmin_test < best_tmin
        best_tmin = tmin_test;
        best_gamma = gamma_test;
        
        Q11_mat = dec2mat(lmisys, xfeas_test, Q11);
        Q12_mat = dec2mat(lmisys, xfeas_test, Q12);
        Q21_mat = dec2mat(lmisys, xfeas_test, Q21);
        Q22_mat = dec2mat(lmisys, xfeas_test, Q22);
        Y11_mat = dec2mat(lmisys, xfeas_test, Y11);
        Y12_mat = dec2mat(lmisys, xfeas_test, Y12);
        Y21_mat = dec2mat(lmisys, xfeas_test, Y21);
        Y22_mat = dec2mat(lmisys, xfeas_test, Y22);
        
        best_L11 = Q11_mat \ Y11_mat;
        best_L12 = Q12_mat \ Y12_mat;
        best_L21 = Q21_mat \ Y21_mat;
        best_L22 = Q22_mat \ Y22_mat;
    end
end

if best_tmin < 0
    disp('观测器LMI求解成功！');
    fprintf('最优 gamma = %.4f, tmin = %.4e\n', best_gamma, best_tmin);
    L11 = best_L11;
    L12 = best_L12;
    L21 = best_L21;
    L22 = best_L22;
    
    fprintf('L11范数: %.4f\n', norm(L11));
    fprintf('L12范数: %.4f\n', norm(L12));
    fprintf('L21范数: %.4f\n', norm(L21));
    fprintf('L22范数: %.4f\n', norm(L22));

end

%% ==================== 9. 误差系统初始化 ====================
e = zeros(n_eta, Ntot);
e(:,1) = [1; -1; 1; -1; 1; -1; 1; -1; 1; -1; 1; -1; 1; -1; 1];

% 初始化切换信号
sigma = zeros(1, Ntot);
mode = 1;
sigma(1) = mode;

% 事件触发参数
Qe = eye(2);
delta = 20;
tau_c = 24;
tau_a = 2.0;
tk = -inf;
xhat_samp = e(1:2, 1);
trigger_times = [];

fprintf('\n=== 事件触发切换信号参数 ===\n');
fprintf('触发阈值 delta = %.2f\n', delta);
fprintf('最大静默时间 tau_c = %.2f s\n', tau_c);
fprintf('最小触发间隔 tau_a = %.2f s\n', tau_a);

%% ==================== 10. 主仿真循环（改用显式欧拉法） ====================
fprintf('\n=== 开始仿真（显式欧拉法） ===\n');

% 初始化闭环状态
x = zeros(2, Ntot);
x(:,1) = [1; -1];

% 初始化扰动状态估计
xi_hat = zeros(2, Ntot);
xi_hat(:,1) = [0; 0];

% 定义固定切换时间段（秒），总和600秒
switch_intervals = [86, 136, 104, 120, 154];
current_time = 0;
segment_idx = 1;
current_subsystem = 1;

for k = 1:Ntot-1
    t_now = k * dt;
    
    % 检查是否需要切换
    if t_now >= current_time + switch_intervals(segment_idx)
        current_time = t_now;
        segment_idx = segment_idx + 1;
        if segment_idx > length(switch_intervals)
            segment_idx = 1;
        end
        current_subsystem = 3 - current_subsystem;
        mode = current_subsystem;
    end
    
    sigma(k+1) = mode;
    
    % ========== 更新真实扰动状态（显式欧拉法） ==========
    if mode == 1
        Wi = W1;
    else
        Wi = W2;
    end
    xi_true(:, k+1) = xi_true(:, k) + dt * (Wi * xi_true(:, k));
    
    % 更新真实故障状态
    z_true(:, k+1) = expm(S * dt) * z_true(:, k);
    
    current_sigma = sigma(k);
    
    % ========== 计算模糊加权矩阵 ==========
    if current_sigma == 1
        % 误差动态矩阵（双求和）
        A_error = mu11(k)*mu11(k)*(H11 - L11*J11) + ...
                  mu11(k)*mu12(k)*(H11 - L11*J12) + ...
                  mu12(k)*mu11(k)*(H12 - L12*J11) + ...
                  mu12(k)*mu12(k)*(H12 - L12*J12);
        
        % 闭环动态矩阵（用于状态更新）
        A_cl = mu11(k)*A11 + mu12(k)*A12 + ...
               mu11(k)*mu11(k)*(B11*K11) + ...
               mu11(k)*mu12(k)*(B11*K12) + ...
               mu12(k)*mu11(k)*(B12*K11) + ...
               mu12(k)*mu12(k)*(B12*K12);
        
        % 模糊加权控制器
        K_sum = mu11(k)*K11 + mu12(k)*K12;
        
        % 模糊加权开环矩阵
        A_sum = mu11(k)*A11 + mu12(k)*A12;
        
        % 模糊加权输入矩阵
        B_sum = mu11(k)*B11 + mu12(k)*B12;
        
        % 扰动和故障补偿矩阵
        PQ_sum = mu11(k)*PQ + mu12(k)*PQ;
        V_sum = mu11(k)*V11 + mu12(k)*V12;
        
    else
        % 误差动态矩阵（双求和）
        A_error = mu21(k)*mu21(k)*(H21 - L21*J21) + ...
                  mu21(k)*mu22(k)*(H21 - L21*J22) + ...
                  mu22(k)*mu21(k)*(H22 - L22*J21) + ...
                  mu22(k)*mu22(k)*(H22 - L22*J22);
        
        % 闭环动态矩阵（用于状态更新）
        A_cl = mu21(k)*A21 + mu22(k)*A22 + ...
               mu21(k)*mu21(k)*(B21*K21) + ...
               mu21(k)*mu22(k)*(B21*K22) + ...
               mu22(k)*mu21(k)*(B22*K21) + ...
               mu22(k)*mu22(k)*(B22*K22);
        
        % 模糊加权控制器
        K_sum = mu21(k)*K21 + mu22(k)*K22;
        
        % 模糊加权开环矩阵
        A_sum = mu21(k)*A21 + mu22(k)*A22;
        
        % 模糊加权输入矩阵
        B_sum = mu21(k)*B21 + mu22(k)*B22;
        
        % 扰动和故障补偿矩阵
        PQ_sum = mu21(k)*PQ + mu22(k)*PQ;
        V_sum = mu21(k)*V21 + mu22(k)*V22;
    end
    
    % ========== 修改1：误差更新用隐式欧拉法（稳定） ==========
    % 原显式欧拉：e(:, k+1) = e(:, k) + dt * (A_error * e(:, k));
    % 改为隐式欧拉：
    I_e = eye(size(A_error));
    e(:, k+1) = (I_e - dt * A_error) \ e(:, k);
    
    % ========== 修改2：状态更新用矩阵指数法（精确） ==========
    % 原显式欧拉：x_dot = ...; x(:, k+1) = x(:, k) + dt * x_dot;
    % 改为矩阵指数法：
    x(:, k+1) = expm(A_cl * dt) * x(:, k);
    
    % 添加扰动和故障补偿（显式，小量）
    x_hat = x(:, k) - e(1:2, k);
    u = -K_sum * x_hat;
    compensation = dt * (B_sum * (PQ_sum * e(3:13, k)) + B_sum * (V_sum * e(14:15, k)));
    x(:, k+1) = x(:, k+1) + compensation;
    
    % 计算扰动状态估计（从误差反推）
    xi_hat(:, k+1) = xi_true(:, k+1) - e(14:15, k+1);
    
    % ========== 事件触发逻辑 ==========
    xhat_cur = e(1:2, k+1);
    e_trig = xhat_samp - xhat_cur;
    val_e = e_trig' * Qe * e_trig;
    val_xh = xhat_cur' * Qe * xhat_cur;
    
    cond_err = (val_e >= delta * max(val_xh, 1e-12));
    cond_tau_c = (t_now - tk >= tau_c);
    cond_tau_a = (t_now - tk >= tau_a);
    
    if cond_tau_a && (cond_err || cond_tau_c)
        tk = t_now;
        xhat_samp = xhat_cur;
        trigger_times(end+1) = tk;
        mode = 3 - mode;
        fprintf('  触发切换: t=%.2fs, 切换到子系统%d\n', t_now, mode);
    end
    
    sigma(k+1) = mode;
    
    % 监控数值稳定性
    if mod(k, round(Ntot/10)) == 0
        fprintf('  进度: %.0f%%, 误差范数: %.4e, 状态范数: %.4e\n', ...
                100*k/Ntot, norm(e(:,k+1)), norm(x(:,k+1)));
    end
    
    % 检查发散
    if norm(x(:, k+1)) > 1e6
        fprintf('⚠️ 警告：状态在 t=%.2f 秒发散！\n', t_now);
        break;
    end
end

fprintf('仿真完成\n');
fprintf('总触发次数: %d\n', length(trigger_times));
fprintf('最终误差范数: %.4e\n', norm(e(:,end)));
fprintf('最终状态范数: %.4e\n', norm(x(:,end)));
fprintf('最终扰动状态: [%.4e, %.4e]\n', xi_true(1,end), xi_true(2,end));

%% ==================== 11. 结果提取 ====================
Tn = size(e,2);
t_plot2 = (0:Tn-1) * dt;

ex = e(1:2, :);
ez = e(3:13, :);
ew = e(14:15, :);






%% ==================== 第三张图：事件触发参数敏感性分析 ====================

% 基准事件触发参数（与原程序保持一致）
delta_base = 20;
tau_c_base = 24;
tau_min_base = 2.0;

% 参数测试范围
delta_set = [5 10 20 40 80];
tau_c_set = [12 18 24 36 48];

% 保存不同参数下的触发次数
count_delta = zeros(size(delta_set));
count_tau_c = zeros(size(tau_c_set));

%% ---------- (a) 不同 delta 下的触发次数 ----------

for ii = 1:length(delta_set)

    delta_test = delta_set(ii);

    last_trigger = 0;
    xhat_samp_test = x(:,1) - e(1:2,1);
    trigger_count = 0;

    for k = 1:Tn-1

        t_now = k*dt;

        % 根据已有仿真轨迹计算当前估计状态
        xhat_cur = x(:,k+1) - e(1:2,k+1);

        % 触发误差
        e_trig = xhat_samp_test - xhat_cur;

        val_e = e_trig' * Qe * e_trig;
        val_xh = xhat_cur' * Qe * xhat_cur;

        % 触发条件
        cond_err = val_e >= delta_test*max(val_xh,1e-12);
        cond_timeout = (t_now-last_trigger) >= tau_c_base;
        cond_min = (t_now-last_trigger) >= tau_min_base;

        if cond_min && (cond_err || cond_timeout)

            trigger_count = trigger_count + 1;
            last_trigger = t_now;

            % 更新采样状态
            xhat_samp_test = xhat_cur;
        end
    end

    count_delta(ii) = trigger_count;
end

%% ---------- (b) 不同 tau_c 下的触发次数 ----------

for ii = 1:length(tau_c_set)

    tau_c_test = tau_c_set(ii);

    last_trigger = 0;
    xhat_samp_test = x(:,1) - e(1:2,1);
    trigger_count = 0;

    for k = 1:Tn-1

        t_now = k*dt;

        % 当前估计状态
        xhat_cur = x(:,k+1) - e(1:2,k+1);

        % 触发误差
        e_trig = xhat_samp_test - xhat_cur;

        val_e = e_trig' * Qe * e_trig;
        val_xh = xhat_cur' * Qe * xhat_cur;

        % 触发条件
        cond_err = val_e >= delta_base*max(val_xh,1e-12);
        cond_timeout = (t_now-last_trigger) >= tau_c_test;
        cond_min = (t_now-last_trigger) >= tau_min_base;

        if cond_min && (cond_err || cond_timeout)

            trigger_count = trigger_count + 1;
            last_trigger = t_now;

            % 更新采样状态
            xhat_samp_test = xhat_cur;
        end
    end

    count_tau_c(ii) = trigger_count;
end

%% ---------- 输出统计结果 ----------

fprintf('\n========== 事件触发参数敏感性分析 ==========\n');

fprintf('\n(a) 不同 delta 下的通信次数：\n');
for ii = 1:length(delta_set)
    fprintf('delta = %6.2f, communication number = %d\n', ...
        delta_set(ii), count_delta(ii));
end

fprintf('\n(b) 不同 tau_c 下的通信次数：\n');
for ii = 1:length(tau_c_set)
    fprintf('tau_c = %6.2f s, communication number = %d\n', ...
        tau_c_set(ii), count_tau_c(ii));
end



%% ---------- 绘制第三张图 ----------

figure('Name','Event-trigger parameter sensitivity', ...
       'NumberTitle','off','Color','w', ...
       'Position',[150 150 1050 430]);

% 子图(a)：delta 对通信次数的影响
subplot(1,2,1);

plot(delta_set,count_delta,'bo-', ...
     'LineWidth',1.6,'MarkerSize',7, ...
     'MarkerFaceColor','b');

xlabel('\delta','FontSize',12);
ylabel('Number of transmissions','FontSize',11);
title('(a) Effect of triggering threshold \delta');

grid on;
box on;
xticks(delta_set);

% 子图(b)：tau_c 对通信次数的影响
subplot(1,2,2);

plot(tau_c_set,count_tau_c,'rs-', ...
     'LineWidth',1.6,'MarkerSize',7, ...
     'MarkerFaceColor','r');

xlabel('\tau_c (s)','FontSize',12);
ylabel('Number of transmissions','FontSize',11);
title('(b) Effect of maximum silence time \tau_c');

grid on;
box on;
xticks(tau_c_set);

set(findall(gcf,'Type','axes'), ...
    'FontName','Times New Roman','FontSize',11);

sgtitle('Sensitivity Analysis of Event-Triggering Parameters');


%% ==================== 第二张图：通信时刻与通信次数对比 ====================

% 固定周期采样间隔：暂时采用原事件触发机制的最小触发间隔
Ts_periodic = tau_a;

% 实际仿真时间
T_end = t_plot2(end);

% 周期采样时刻（不重复计算初始时刻0）
periodic_times = Ts_periodic:Ts_periodic:T_end;

% 事件触发时刻
event_times = trigger_times(:)';

% 只保留仿真时间范围内的触发时刻
event_times = event_times(event_times >= 0 & event_times <= T_end);

% 两种机制的通信次数
N_event = length(event_times);
N_periodic = length(periodic_times);

% 通信次数降低比例
if N_periodic > 0
    reduction_rate = (N_periodic-N_event)/N_periodic*100;
else
    reduction_rate = NaN;
end

% 计算累计通信次数
cum_event = arrayfun(@(tt) sum(event_times <= tt), t_plot2);
cum_periodic = arrayfun(@(tt) sum(periodic_times <= tt), t_plot2);

% 计算事件触发间隔
if length(event_times) >= 2
    event_intervals = diff(event_times);
    min_event_interval = min(event_intervals);
    mean_event_interval = mean(event_intervals);
else
    min_event_interval = NaN;
    mean_event_interval = NaN;
end

% 输出通信统计结果
fprintf('\n========== 通信性能对比 ==========\n');
fprintf('仿真时间：%.2f s\n', T_end);
fprintf('周期采样间隔：%.2f s\n', Ts_periodic);
fprintf('周期采样通信次数：%d\n', N_periodic);
fprintf('事件触发通信次数：%d\n', N_event);
fprintf('通信次数降低比例：%.2f%%\n', reduction_rate);
fprintf('事件触发最小间隔：%.4f s\n', min_event_interval);
fprintf('事件触发平均间隔：%.4f s\n', mean_event_interval);

% ==================== 绘图 ====================

figure('Name','Communication comparison', ...
       'NumberTitle','off','Color','w', ...
       'Position',[150 150 1100 650]);

% 子图(a)：两种机制的通信时刻
subplot(2,1,1);

hold on;

if ~isempty(periodic_times)
    stem(periodic_times, 1.2*ones(size(periodic_times)), ...
        'b.','LineWidth',1.0,'MarkerSize',7);
end

if ~isempty(event_times)
    stem(event_times, 2.0*ones(size(event_times)), ...
        'r.','LineWidth',1.0,'MarkerSize',7);
end

ylim([0.5 2.5]);
yticks([1.2 2.0]);
yticklabels({'Periodic sampling','Event-triggered'});
xlim([0 T_end]);

xlabel('Time (s)');
ylabel('Communication instants');
title('(a) Comparison of communication instants');

legend('Periodic sampling','Event-triggered', ...
       'Location','best');

grid on;
box on;

% 子图(b)：累计通信次数
subplot(2,1,2);

plot(t_plot2,cum_periodic,'b--','LineWidth',1.6);
hold on;
plot(t_plot2,cum_event,'r-','LineWidth',1.6);

xlabel('Time (s)');
ylabel('Cumulative number of transmissions');

title('(b) Cumulative number of communications');

legend('Periodic sampling','Event-triggered', ...
       'Location','northwest');

grid on;
box on;
xlim([0 T_end]);

set(findall(gcf,'Type','axes'), ...
    'FontName','Times New Roman','FontSize',11);


% 故障估计
f1_true = f_plot(:).';
f1_true = f1_true(1:Tn);
f2_true = 0.5 * f1_true;
f1_hat = f1_true - (PQ * ez);
f2_hat = 0.5 * f1_hat;
scale_font=2
%% ==================== 12. 绘图 ====================

% 图1：全部误差分量
figure('Name', '误差', 'NumberTitle', 'off', 'Color','w', ...
       'Position', [50, 500, 1200, 600]);

colors = jet(15);
hold on;
for i = 1:15
    plot(t_plot2, e(i,:), 'Color', colors(i,:), 'LineWidth', 1.2, ...
         'DisplayName', sprintf('e_{%d}(t)', i));
end
hold off;
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('系统误差', 'FontSize', 20);
legend('Location', 'eastoutside', 'FontSize', 16);
scale_font=2
grid on;

% 图2：双通道故障信号
figure('Name', '图2：双通道故障信号', 'NumberTitle', 'off', 'Color', 'w', ...
       'Position', [1300, 500, 1000, 400]);

subplot(1,2,1);
plot(t_plot2, f1_true, 'b-', 'LineWidth', 1.5); hold on;
plot(t_plot2, f1_hat, 'r--', 'LineWidth', 1.5);
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('系统1的故障及其估计', 'FontSize', 20);

legend('真实值', '估计值', 'Location', 'best','FontSize', 16);
grid on;

subplot(1,2,2);
plot(t_plot2, f2_true, 'b-', 'LineWidth', 1.5); hold on;
plot(t_plot2, f2_hat, 'r--', 'LineWidth', 1.5);
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('系统2的故障及其估计', 'FontSize', 20);

legend('真实值', '估计值', 'Location', 'best','FontSize', 16);
grid on;

% 图3：切换信号与触发时刻
figure('Name', '图3：切换信号', 'NumberTitle', 'off', 'Color', 'w', ...
       'Position', [50, 50, 1000, 400]);

subplot(2,1,1);
stairs(t_plot2, sigma, 'r-', 'LineWidth', 1.5);
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('切换信号', 'FontSize', 20);

ylim([0.5 2.5]); yticks([1 2]); grid on;

subplot(2,1,2);
if ~isempty(trigger_times)
    stem(trigger_times, ones(size(trigger_times)), 'filled', 'LineWidth', 1.2);
end
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('触发时刻', 'FontSize', 20);

grid on;

% 图4：闭环系统状态响应
figure('Name', 'System performance', 'NumberTitle', 'off', 'Color','w', ...
       'Position', [100, 100, 1000, 500]);

x1 = x(1, :);
x2 = x(2, :);

plot(t_plot2, x1, 'b-', 'LineWidth', 1.5); hold on;
plot(t_plot2, x2, 'r--', 'LineWidth', 1.5);
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('系统的状态响应', 'FontSize', 20);

legend('x_1(t)', 'x_2(t)', 'Location', 'best', 'FontSize', 16);
grid on;

% 图5：扰动信号及其估计
figure('Name', 'Disturbance and its estimation', 'NumberTitle', 'off', 'Color', 'w', ...
       'Position', [100, 100, 1200, 800]);

t1 = 0:dt:600;
V_display = [50 5];
d1_true = V_display(1) * xi_true(1,:) + V_display(2) * xi_true(2,:);
d2_true = 0.5 * d1_true;
xi_hat = xi_true - ew;
d1_hat = V_display(1) * xi_hat(1,:) + V_display(2) * xi_hat(2,:);
d2_hat = 0.5 * d1_hat;

tlo = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(t1, d1_true, '-', 'LineWidth', 1.2, 'DisplayName', 'True'); hold on;
plot(t1, d1_hat, '--', 'LineWidth', 1.2, 'DisplayName', 'Estimated');
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('系统1的扰动及其估计值', 'FontSize', 20);

legend('真实值', '估计值', 'Location', 'best', 'FontSize', 16);
grid on;

nexttile;
plot(t1, d2_true, '-', 'LineWidth', 1.2, 'DisplayName', 'True'); hold on;
plot(t1, d2_hat, '--', 'LineWidth', 1.2, 'DisplayName', 'Estimated');
set(gca,'FontSize',18);
xlabel('时间 (s)', 'FontSize', 20);
ylabel('系统2的扰动及其估计值', 'FontSize', 20);

legend('真实值', '估计值', 'Location', 'best', 'FontSize', 16);
grid on;

linkaxes(findall(gcf, 'Type', 'axes'), 'x');


