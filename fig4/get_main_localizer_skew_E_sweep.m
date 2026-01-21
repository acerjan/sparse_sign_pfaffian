function [localizer_E_sweep] = get_main_localizer_skew_E_sweep(options)

arguments
    options.data_fname = ''
    options.do_test = 0
    options.do_save_loop = 1
    options.do_plot = 0
end


fname_out = "main";


% change implementation here
% 
%func_sign_pf = @signature2A;


kappa = 4;
kappa_unit =  0.01*2*pi;

nOmega = 21;

[E_i, E_f, N_E_lambd] = deal(0.8, 0.9, nOmega); % normalized freq: omega
% [E_i, E_f, N_E_lambd] = deal(0.2, 0.15, 121); % normalized freq: omega


strGen = @(nn) sprintf("%02ip%02i",floor(nn),round(100*(nn - floor(nn))));
suffix = "_out_E_sweep_" + strGen(kappa) + "_" + strGen(E_i) + "_" + strGen(E_f) + "_" + N_E_lambd;



% ====================
% Set photonic system
% ====================

if isempty(options.data_fname)

    if options.do_test
        [Lx, Ly, numPtsPerHalfWavelength] = deal(1.2, 1.2, 15);
        fname_rod = "lattice_test.txt";
        fname_sq = "lattice_v_test.txt";
        L_scale = 1 + sqrt(2);
    else
        [Lx, Ly, numPtsPerHalfWavelength] = deal(2.5, 2.5, 40);
        fname_rod = "lattice_ab1.txt";
        fname_sq = "lattice_ab1_v.txt";
        L_scale = 1 + sqrt(2);
        % %
        % [Lx, Ly, numPtsPerHalfWavelength] = deal(2.5, 2.5, 40);
        % fname_rod = "lattice_ab2.txt";
        % fname_sq = "lattice_ab2_v.txt";
        % L_scale = 3 + 2*sqrt(2);
    end

    moScale = 1;
    [nPtsX, nPtsY, XX, YY, WW, HH, C2, II, epsMuSys] = ...
        get_mat(fname_rod, fname_sq, Lx, Ly, numPtsPerHalfWavelength, L_scale=L_scale, moScale=moScale, do_plot=options.do_plot);

    % suffix = "_" + strGen(Lx) + "_" + strGen(Ly) + "_" + numPtsPerHalfWavelength + "_out_E_sweep_" + strGen(kappa) + "_" + strGen(E_i) + "_" + strGen(E_f) + "_" + N_E_lambd;

    save(fname_out + suffix + "_mat.mat", "XX", "YY", "HH", "C2", "II")

else
    load(options.data_fname, "XX", "YY", "HH", "C2", "II")
    fname_out = options.data_fname;
end



% ===============
% Localizer E
% ===============

tab_E_lambd = linspace(E_i, E_f, N_E_lambd);

%
localizer_E_sweep.tab_E_lambd = tab_E_lambd;
localizer_E_sweep.kappa = kappa;
localizer_E_sweep.kappa_unit = kappa_unit;


tab_L_gap = zeros(N_E_lambd, 1);
tab_L_index = zeros(N_E_lambd, 1);

tic
for ii=1:N_E_lambd
    fprintf([repmat('\b', 1, 200), 'ii/N_E_lambd: %d/%d '], ii, N_E_lambd);
    % disp(ii + "/" + N_E_lambd_0)
    
    % get localizer
    L_skew = get_L_skew(XX, YY, HH, C2, II, kappa*kappa_unit, tab_E_lambd(ii)*2*pi);
    
    L_skew = 1i*L_skew;
    assert(isequal(L_skew,-transpose(L_skew)));

    %size(L_skew)
    %assert(false);

    % get signature Pfaffian, local gap
    %[gap_i, index_i] = func_sign_pf(L_skew);
    [detPsg,detDsg] = get_sign_tacho(L_skew);
    index_i = detPsg*detDsg;
    gap_i_vec = abs(eigs(L_skew,1,'sm'));

    tab_L_gap(ii) = min(gap_i_vec);
    tab_L_index(ii) = index_i;
    
    if options.do_save_loop
        save("tmp_" + fname_out + suffix + "_" + mod(ii,2) + ".mat", "ii", "localizer_E_sweep", "tab_L_gap", "tab_L_index");
    end
end
toc


%
localizer_E_sweep.tab_L_gap = tab_L_gap;
localizer_E_sweep.tab_L_index = tab_L_index;



% Save
% 
% [file_pathstr, file_name, file_ext] = fileparts(matlab.desktop.editor.getActiveFilename);
% save(file_name+".mat")
save(fname_out + suffix + ".mat", "localizer_E_sweep")

end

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
