function [] = conf_tacho_tb()
% test function to show behaviour of index value


%%
% index change wrt tc
N_tc = 60;
tab_tc = linspace(0, 4, N_tc);

tab_index_0old = zeros(N_tc, 1);
tab_gap_0old = zeros(N_tc, 1);

tab_index_0new = zeros(N_tc, 1);
tab_gap_0new = zeros(N_tc, 1);
for i_tc=1:N_tc
    [L_skew, index_i, gap_i] = get_L_here(tab_tc(i_tc), [0, 0, 0]);
    tab_index_0old(i_tc) = index_i;
    tab_gap_0old(i_tc) = gap_i;

    assert(isequal(L_skew,-transpose(L_skew)));

    % get signature Pfaffian, local gap
    %[gap_i, index_i] = func_sign_pf(L_skew);
    [detPsg,detDsg] = get_sign_tacho(L_skew);
    index_i = detPsg*detDsg;
    gap_i_vec = abs(eigs(L_skew,1,'sm'));

    tab_gap_0new(i_tc) = min(gap_i_vec);
    tab_index_0new(i_tc) = index_i;
end

%%
% index change wrt x
tc_1 = 0.3;
N_x = 60;
tab_x_lambd = linspace(-6, 6, N_x);

tab_index_1old = zeros(N_x, 1);
tab_gap_1old = zeros(N_x, 1);

tab_index_1new = zeros(N_x, 1);
tab_gap_1new = zeros(N_x, 1);

for i_x=1:N_x
    [L_skew, index_i, gap_i] = get_L_here(tc_1, [tab_x_lambd(i_x), 0., 0]);
    tab_index_1old(i_x) = index_i;
    tab_gap_1old(i_x) = gap_i;

    assert(isequal(L_skew,-transpose(L_skew)));

    % get signature Pfaffian, local gap
    %[gap_i, index_i] = func_sign_pf(L_skew);
    [detPsg,detDsg] = get_sign_tacho(L_skew);
    index_i = detPsg*detDsg;
    gap_i_vec = abs(eigs(L_skew,1,'sm'));

    tab_gap_1new(i_x) = min(gap_i_vec);
    tab_index_1new(i_x) = index_i;
end

save("conf_tacho_pr4_new.mat","tab_tc","tab_x_lambd","tab_index_0old","tab_index_0new","tab_gap_0old","tab_gap_0new","tab_index_1old","tab_index_1new","tab_gap_1old","tab_gap_1new");

end

function [L_skew, index, gap] = get_L_here(tc,lambd)

    load('qc4_data.mat','H0_chern','X','Y');

    H = get_H(tc,H0_chern);

    N_site_tot = size(H, 1);

    Iden0 = speye(N_site_tot/2);
    Zero0 = Iden0 * 0;

    Q = [    Iden0,    Zero0,    Zero0, -1j*Iden0 ;
            Zero0,    Iden0, 1j*Iden0,     Zero0 ;
            Zero0, 1j*Iden0,    Iden0,     Zero0 ;
        -1j*Iden0,    Zero0,    Zero0,     Iden0] * 1/sqrt(2);

    %X = sparse(1:1:N_site_tot, 1:1:N_site_tot, [lattice(:,1);lattice(:,1)] );
    %Y = sparse(1:1:N_site_tot, 1:1:N_site_tot, [lattice(:,2);lattice(:,2)] );

    Iden = speye(N_site_tot);

    x = lambd(1);
    y = lambd(2);
    E = lambd(3);
    kappa = 1;
    %sk57ad.f

    % localizer
    L = [                kappa*(X-x*Iden), kappa*(Y-y*Iden) - 1j*(H-E*Iden) ;
        kappa*(Y-y*Iden) + 1j*(H-E*Iden),                -kappa*(X-x*Iden)];

    % skew matrix to use in the pfaffian
    L_skew = 1j * Q' * L * Q;
    assert(issymmetric(L_skew, "skew"))
    %disp(size(L_skew));

    % calculate index, gap
    
    [gap, index] = signature2A(L_skew);
    
end

function H = get_H(tc,H0_chern)
    sy = sparse( [0, -1j; 1j, 0] );
    H = sparse(get_H_TR(H0_chern,kron(eye(size(H0_chern,1)/2),sy)*tc));
end

%%
function H_TR = get_H_TR(H, C)
%  TR symmetric Hamiltonian from Chern Hamiltonian

H_TR = [ H,       C ;
        C', conj(H)];

end


%%
function [gap,index]= signature2A(X)
% Dimension zero, Class D index, the sign of the Pfaffian
%
% Not fast due to the use of dense matrices.
% Also computes the  gap  of the matrix at 0.
%
% It is assumed the input  X  is square, real and antisymmetric
% so this is  -i  times the 0D Hamiltonian, which is pure imaginary
% and Hermitian.
%
% --Terry A. Loring, February 11,2015.


tolerance = 10^(-6);
max_iterations = 40;

n = size(X,1);


% first we estimate inverse of the norm of the inverse, with sparse methods
[L,U,P,Q,R] = lu(X,'vector');
L_s = L';
U_s = U';
R2 = R^2;
Pt(P)=1:length(P);

v = ones(n,1);

delta = 1/norm(v);
v = delta*v;
delta_old = delta;

for p = 1:max_iterations
    v = L_s\(U_s\v);
    v = v(Pt);
    v = R2\v;
    v = v(P);
    v = U\(L\v);
    delta = 1/norm(v);
    if delta <= (5*eps)^2 || abs(delta_old/delta - 1) < tolerance, break, end
    v = delta*v;
    delta_old=delta;
end
gap = sqrt(delta);

clear L U P Q R

%For now, need to work with a dense matrix to get the sign of the Pfaffian
signErr = (-1)^((1/4)*size(X,1));   % to correct Pf for the -i

%For now, need to work with a dense matrix.
X_full = full(X);


% Want just the sign of the Pfaffian
% NOTE: This is where we're going to integrate new stuff (CMS)
[W,H] = hess(X_full);
clear X_full
% pf(X) = det(W)*pf(H) and H is tridiagonal and skew.
det_W = det(W);
clear W
pf = (-1)^(det_W < 0);
for j=1:2:size(H,1)
    pf = pf * (-1)^(H(j,j+1) < 0);
end
index = pf*signErr;


end
