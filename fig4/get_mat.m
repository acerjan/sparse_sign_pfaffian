function [nPtsX, nPtsY, XX, YY, WW, HH, C2, II, epsMuSys] = get_mat(fname_rod, fname_sq, Lx, Ly, numPtsPerHalfWavelength, options)

arguments
    fname_rod, fname_sq, Lx, Ly, numPtsPerHalfWavelength, 
    options.do_plot = 1
    options.moScale = 1
    options.L_scale = 1
end

moScale = options.moScale;

% moScale = 1;
L_scale = options.L_scale;
% ax = 1;
% ay = 1;
% omegaLook = 0.7*(2*pi/ay);

% kappa = 0.04*(2*pi/ax);

% numPtsPerHalfWavelength = 30; %6; %30;
% nUCx = 3; %2; %4;
% nUCy = 3; %3; %6;

holeRad = 0.15;
squareWid = 0.2;

epsBkg = 1;
epsSqr = 16;
epsHole = 11.56;
epsSqrMO = 6;

muAll = 1;

polz = 'TE';

BC = [0, 0];

% [epsMuSysTM, epsMuSysTE, epsMuSysTM_InvSqrt, epsMuSysTE_InvSqrt, nPtsX, nPtsY, dx, dy, Xcoords, Ycoords, epsDiag, epsOffDiag] = sachin_eps_mu_gen_sw(ax,ay,nUCxTot,nUCyTot,nUCx,nUCy,numPtsPerHalfWavelength,squareWid,holeRad,epsBkg,epsSqr,epsHole,epsSqrMO,muAll,moScale);
[epsMuSysTM, epsMuSysTE, epsMuSysTM_InvSqrt, epsMuSysTE_InvSqrt, nPtsX, nPtsY, dx, dy, Xcoords, Ycoords, epsDiag, epsOffDiag] = ...
    ab_eps_mu_gen(fname_rod, fname_sq, L_scale, Lx, Ly, numPtsPerHalfWavelength, squareWid,holeRad, epsBkg, epsSqr, epsHole, epsSqrMO, muAll, moScale);
[WW,XX,YY] = gen_2d_yee_derivs_coords_imag(nPtsX,nPtsY,dx,dy,0,0,BC,polz);
[C2] = gen_C2(nPtsX,nPtsY,BC,polz);
switch polz
    case 'TM'
        [~,epsMuSysTM_InvSqrt,~,~] = trim_to_PEC(WW,epsMuSysTM_InvSqrt,XX,YY,BC,polz);
        [WW,epsMuSysTM,XX,YY] = trim_to_PEC(WW,epsMuSysTM,XX,YY,BC,polz);
        [~,~,epsMuSys_InvSqrt] = check_and_sym(XX,YY,epsMuSysTM_InvSqrt,WW,C2,nPtsX,nPtsY,BC,polz);
        [XX,YY,epsMuSys] = check_and_sym(XX,YY,epsMuSysTM,WW,C2,nPtsX,nPtsY,BC,polz);
    case 'TE'
        [~,epsMuSysTE_InvSqrt,~,~] = trim_to_PEC(WW,epsMuSysTE_InvSqrt,XX,YY,BC,polz);
        [WW,epsMuSysTE,XX,YY] = trim_to_PEC(WW,epsMuSysTE,XX,YY,BC,polz);
        [~,~,epsMuSys_InvSqrt] = check_and_sym(XX,YY,epsMuSysTE_InvSqrt,WW,C2,nPtsX,nPtsY,BC,polz);
        [XX,YY,epsMuSys] = check_and_sym(XX,YY,epsMuSysTE,WW,C2,nPtsX,nPtsY,BC,polz);
end

yFixed = 0;
%xVec = -0.5*ax:(3*dx):2*ax;
%xVec = -(ax*nUCx/2 + ax/2):(2*dx):(ax*nUCx/2 + ax/2); %-0.5*ax:(2*dx):(ax*nUCx + ax);
xVec = 0;

gapVec = zeros(length(xVec),1);
indVec = zeros(length(xVec),1);

% kk>1:
II = speye(size(WW));
HH = epsMuSys_InvSqrt*WW*epsMuSys_InvSqrt;
assert(ishermitian(HH));

checkHH = C2*HH*C2 - conj(HH);
%figure(1); imagesc(imag(HH));
%figure(2); imagesc(imag(C2*HH*C2));
assert(sum(sum(abs(checkHH)))<1e-9);
% assert(false);

y_uc = (-(nPtsY-1)/2:(nPtsY-1)/2)*dy;
x_uc = (-(nPtsX-1)/2:(nPtsX-1)/2)*dx;
tab_epsDiag = reshape(diag(epsDiag), nPtsX, nPtsY);
tab_epsOffDiag = reshape(diag(epsOffDiag), nPtsX, nPtsY);

if options.do_plot 
    figure
    imagesc(x_uc, y_uc, tab_epsDiag')
    colorbar()
    xlabel('Position, x')
    ylabel('Position, y')
    axis square
    set(gca, 'YDir', 'normal');
    title("epsDiag")
    
    figure
    imagesc(x_uc, y_uc, imag(tab_epsOffDiag'))
    colorbar()
    xlabel('Position, x')
    ylabel('Position, y')
    axis square
    set(gca, 'YDir', 'normal');
    title("epsOffDiag")
end

end