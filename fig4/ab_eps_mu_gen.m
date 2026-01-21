function [epsMuSysTM, epsMuSysTE, epsMuSysTM_InvSqrt, epsMuSysTE_InvSqrt, Nx, Ny, dx, dy, Xcoords, Ycoords, epsDiag, epsOffDiag] ...
    = ab_eps_mu_gen(fname_rod, fname_sq, L_scale, Lx, Ly, nPts, squareWid, rodR, epsBkg, epsSqr, epsHole, epsSqrMO, muAll, moScale)
    % = ab_eps_mu_gen(ax,ay,nUCxTot,nUCyTot,nUCx,nUCy,nPts,squareWid,rodR,epsBkg,epsSqr,epsHole,epsSqrMO,muAll,moScale)

    assert(muAll == 1);

    Nx = round(Lx*L_scale*nPts);
    Ny = round(Ly*L_scale*nPts);

    % Ensure Nx is even!
    Nx = 2*floor(Nx/2);
    Ny = 2*floor(Ny/2);
    dx = Lx*L_scale/Nx;
    dy = Ly*L_scale/Ny;

    % Grid
    y_uc = (-(Ny-1)/2:(Ny-1)/2)*dy;
    assert(length(y_uc)==Ny);
    x_uc = (-(Nx-1)/2:(Nx-1)/2)*dx;
    assert(length(x_uc)==Nx);
    %[X,Y] = meshgrid(x_uc,y_uc);
    [Ycoords,Xcoords] = meshgrid(y_uc,x_uc);
    

    %% matrices for M = diag(mu, eps)
    epsDiag = epsBkg*ones(Nx,Ny);
    epsOffDiag = zeros(Nx,Ny);
    muDiag = muAll*ones(Nx,Ny);
    muOffDiag = zeros(Nx,Ny);

    %% matrices for M^-1, M^(1/2), and M^(-1/2)
    
    function [retVal] = approxIsEqual(mat1,mat2)
        errorTol = 1e-9;
        checkXX = mat1-mat2;
        retVal = (sum(sum(abs(checkXX)))<errorTol);
    end
    
    % eps for background 
    epsTensorBkgPixel = [epsBkg, 0; 0, epsBkg];
    [VV,EE] = eig(epsTensorBkgPixel);
    epsTensorBkgPixelInverse = VV*diag(1./diag(EE))*inv(VV);
    epsTensorBkgPixelSqrt = VV*diag(sqrt(diag(EE)))*inv(VV);
    epsTensorBkgPixelInvSqrt = VV*diag(1./sqrt(diag(EE)))*inv(VV);

    assert(approxIsEqual(epsTensorBkgPixel,VV*EE*inv(VV)));
    assert(approxIsEqual(epsTensorBkgPixel*epsTensorBkgPixelInverse, eye(2)));
    assert(approxIsEqual(epsTensorBkgPixelSqrt*epsTensorBkgPixelInvSqrt, eye(2)));
    assert(approxIsEqual(epsTensorBkgPixelSqrt*epsTensorBkgPixelSqrt,epsTensorBkgPixel));
    assert(approxIsEqual(epsTensorBkgPixelInvSqrt*epsTensorBkgPixel*epsTensorBkgPixelInvSqrt, eye(2)));

    assert(ishermitian(epsTensorBkgPixelInverse));
    assert(ishermitian(epsTensorBkgPixelSqrt));
    assert(ishermitian(epsTensorBkgPixelInvSqrt));
    
    % eps for square upper part
    epsTensorSqrUpPixel = [epsSqr, 1i*epsSqrMO*moScale; -1i*epsSqrMO*moScale, epsSqr];
    [VV,EE] = eig(epsTensorSqrUpPixel);
    epsTensorSqrUpPixelInverse = VV*diag(1./diag(EE))*inv(VV);
    epsTensorSqrUpPixelSqrt = VV*diag(sqrt(diag(EE)))*inv(VV);
    epsTensorSqrUpPixelInvSqrt = VV*diag(1./sqrt(diag(EE)))*inv(VV);

    assert(approxIsEqual(epsTensorSqrUpPixel,VV*EE*inv(VV)));
    assert(approxIsEqual(epsTensorSqrUpPixel*epsTensorSqrUpPixelInverse, eye(2)));
    assert(approxIsEqual(epsTensorSqrUpPixelSqrt*epsTensorSqrUpPixelInvSqrt, eye(2)));
    assert(approxIsEqual(epsTensorSqrUpPixelSqrt*epsTensorSqrUpPixelSqrt,epsTensorSqrUpPixel));
    assert(approxIsEqual(epsTensorSqrUpPixelInvSqrt*epsTensorSqrUpPixel*epsTensorSqrUpPixelInvSqrt, eye(2)));

    assert(ishermitian(epsTensorSqrUpPixelInverse));
    assert(ishermitian(epsTensorSqrUpPixelSqrt));
    assert(ishermitian(epsTensorSqrUpPixelInvSqrt));

    % eps for square lower part
    epsTensorSqrDnPixel = [epsSqr, -1i*epsSqrMO*moScale; 1i*epsSqrMO*moScale, epsSqr];
    [VV,EE] = eig(epsTensorSqrDnPixel);
    epsTensorSqrDnPixelInverse = VV*diag(1./diag(EE))*inv(VV);
    epsTensorSqrDnPixelSqrt = VV*diag(sqrt(diag(EE)))*inv(VV);
    epsTensorSqrDnPixelInvSqrt = VV*diag(1./sqrt(diag(EE)))*inv(VV);

    assert(approxIsEqual(epsTensorSqrDnPixel,VV*EE*inv(VV)));
    assert(approxIsEqual(epsTensorSqrDnPixel*epsTensorSqrDnPixelInverse, eye(2)));
    assert(approxIsEqual(epsTensorSqrDnPixelSqrt*epsTensorSqrDnPixelInvSqrt, eye(2)));
    assert(approxIsEqual(epsTensorSqrDnPixelSqrt*epsTensorSqrDnPixelSqrt,epsTensorSqrDnPixel));
    assert(approxIsEqual(epsTensorSqrDnPixelInvSqrt*epsTensorSqrDnPixel*epsTensorSqrDnPixelInvSqrt, eye(2)));

    assert(ishermitian(epsTensorSqrDnPixelInverse));
    assert(ishermitian(epsTensorSqrDnPixelSqrt));
    assert(ishermitian(epsTensorSqrDnPixelInvSqrt));

    % eps for rod
    epsTensorHolePixel = [epsHole, 0; 0, epsHole];
    [VV,EE] = eig(epsTensorHolePixel);
    epsTensorHolePixelInverse = VV*diag(1./diag(EE))*inv(VV);
    epsTensorHolePixelSqrt = VV*diag(sqrt(diag(EE)))*inv(VV);
    epsTensorHolePixelInvSqrt = VV*diag(1./sqrt(diag(EE)))*inv(VV);

    assert(approxIsEqual(epsTensorHolePixel,VV*EE*inv(VV)));
    assert(approxIsEqual(epsTensorHolePixel*epsTensorHolePixelInverse, eye(2)));
    assert(approxIsEqual(epsTensorHolePixelSqrt*epsTensorHolePixelInvSqrt, eye(2)));
    assert(approxIsEqual(epsTensorHolePixelSqrt*epsTensorHolePixelSqrt,epsTensorHolePixel));
    assert(approxIsEqual(epsTensorHolePixelInvSqrt*epsTensorHolePixel*epsTensorHolePixelInvSqrt, eye(2)));

    assert(ishermitian(epsTensorHolePixelInverse));
    assert(ishermitian(epsTensorHolePixelSqrt));
    assert(ishermitian(epsTensorHolePixelInvSqrt));

    epsInvDiag = epsTensorBkgPixelInverse(1,1)*ones(Nx,Ny);
    epsInvOffDiag = epsTensorBkgPixelInverse(1,2)*ones(Nx,Ny);
    muInvDiag = (1/muAll)*ones(Nx,Ny);
    muInvOffDiag = zeros(Nx,Ny);

    epsSqrtDiag = epsTensorBkgPixelSqrt(1,1)*ones(Nx,Ny);
    epsSqrtOffDiag = epsTensorBkgPixelSqrt(1,2)*ones(Nx,Ny);
    muSqrtDiag = sqrt(muAll)*ones(Nx,Ny);
    muSqrtOffDiag = zeros(Nx,Ny);

    epsInvSqrtDiag = epsTensorBkgPixelInvSqrt(1,1)*ones(Nx,Ny);
    epsInvSqrtOffDiag = epsTensorBkgPixelInvSqrt(1,2)*ones(Nx,Ny);
    muInvSqrtDiag = (1/sqrt(muAll))*ones(Nx,Ny);
    muInvSqrtOffDiag = zeros(Nx,Ny);

    
    %% filling in:

    % centers of rods and squares
    
    lattice_rod = importdata(fname_rod, ' ')*L_scale; % format: [x,y]
    N_site_rod = size(lattice_rod,1);
    
    lattice_sq = importdata(fname_sq, ' ')*L_scale;
    N_site_sq = size(lattice_sq,1);
    lattice_sq_up = lattice_sq + [0,1]*squareWid/4;
    lattice_sq_down = lattice_sq - [0,1]*squareWid/4;

    % rod
    for rr=1:N_site_rod
        rodMat = ((Xcoords-lattice_rod(rr,1))/rodR).^2 + ((Ycoords-lattice_rod(rr,2))/rodR).^2;
        % filling in M:
        epsDiag(rodMat<=1) = epsHole;
        epsOffDiag(rodMat<=1) = 0;

        % filling in M^-1
        epsInvDiag(rodMat<=1) = epsTensorHolePixelInverse(1,1);
        epsInvOffDiag(rodMat<=1) = epsTensorHolePixelInverse(1,2);

        % filling in M^(1/2)
        epsSqrtDiag(rodMat<=1) = epsTensorHolePixelSqrt(1,1);
        epsSqrtOffDiag(rodMat<=1) = epsTensorHolePixelSqrt(1,2);

        % filling in M^(-1/2)
        epsInvSqrtDiag(rodMat<=1) = epsTensorHolePixelInvSqrt(1,1);
        epsInvSqrtOffDiag(rodMat<=1) = epsTensorHolePixelInvSqrt(1,2);
    end
    
    % square up
    for rr=1:N_site_sq
        rodMat = (abs(Xcoords-lattice_sq_up(rr,1)) <= squareWid/2) & (abs(Ycoords-lattice_sq_up(rr,2)) <= squareWid/4);
        % filling in M:
        epsDiag(rodMat) = epsTensorSqrUpPixel(1,1);
        epsOffDiag(rodMat) = epsTensorSqrUpPixel(1,2);

        % filling in M^-1
        epsInvDiag(rodMat) = epsTensorSqrUpPixelInverse(1,1);
        epsInvOffDiag(rodMat) = epsTensorSqrUpPixelInverse(1,2);

        % filling in M^(1/2)
        epsSqrtDiag(rodMat) = epsTensorSqrUpPixelSqrt(1,1);
        epsSqrtOffDiag(rodMat) = epsTensorSqrUpPixelSqrt(1,2);

        % filling in M^(-1/2)
        epsInvSqrtDiag(rodMat) = epsTensorSqrUpPixelInvSqrt(1,1);
        epsInvSqrtOffDiag(rodMat) = epsTensorSqrUpPixelInvSqrt(1,2);
    end

    % square down
    for rr=1:N_site_sq
        rodMat = (abs(Xcoords-lattice_sq_down(rr,1)) <= squareWid/2) & (abs(Ycoords-lattice_sq_down(rr,2)) <= squareWid/4);
        % filling in M:
        epsDiag(rodMat) = epsTensorSqrDnPixel(1,1);
        epsOffDiag(rodMat) = epsTensorSqrDnPixel(1,2);

        % filling in M^-1
        epsInvDiag(rodMat) = epsTensorSqrDnPixelInverse(1,1);
        epsInvOffDiag(rodMat) = epsTensorSqrDnPixelInverse(1,2);

        % filling in M^(1/2)
        epsSqrtDiag(rodMat) = epsTensorSqrDnPixelSqrt(1,1);
        epsSqrtOffDiag(rodMat) = epsTensorSqrDnPixelSqrt(1,2);

        % filling in M^(-1/2)
        epsInvSqrtDiag(rodMat) = epsTensorSqrDnPixelInvSqrt(1,1);
        epsInvSqrtOffDiag(rodMat) = epsTensorSqrDnPixelInvSqrt(1,2);
    end

    % %% checking:
    % figure(11); imagesc(real(epsDiag')); % can plot here.
    % axis square;
    % figure(12); imagesc(imag(epsOffDiag'));
    % axis square;
    % %assert(false);

    %% output formatting:
    nVals = Nx*Ny;
    z0 = sparse(nVals,nVals);

    % constructing and checking M
    epsDiag = diag(sparse(reshape(epsDiag,Nx*Ny,1)));
    epsOffDiag = diag(sparse(reshape(epsOffDiag,Nx*Ny,1)));
    muDiag = diag(sparse(reshape(muDiag,Nx*Ny,1)));
    muOffDiag = diag(sparse(reshape(muOffDiag,Nx*Ny,1)));
    
    epsMuSysTM = [muDiag, 1i*muOffDiag, z0;...
                  -1i*muOffDiag, muDiag, z0;...
                  z0, z0, epsDiag];
    epsMuSysTE = [muDiag, z0, z0;...
                  z0, epsDiag, 1*epsOffDiag;...
                  z0, -1*epsOffDiag, epsDiag];

    assert(ishermitian(epsMuSysTM));
    assert(ishermitian(epsMuSysTE));
    assert(issparse(epsMuSysTM));
    assert(issparse(epsMuSysTE));

    % constructing and checking M^-1
    epsInvDiag = diag(sparse(reshape(epsInvDiag,Nx*Ny,1)));
    epsInvOffDiag = diag(sparse(reshape(epsInvOffDiag,Nx*Ny,1)));
    muInvDiag = diag(sparse(reshape(muInvDiag,Nx*Ny,1)));
    muInvOffDiag = diag(sparse(reshape(muInvOffDiag,Nx*Ny,1)));
    
    epsMuSysTM_Inv = [muInvDiag, muInvOffDiag, z0;...
                  -1*muInvOffDiag, muInvDiag, z0;...
                  z0, z0, diag(sparse(1./diag(epsDiag)))];
    epsMuSysTE_Inv = [muInvDiag, z0, z0;...
                  z0, epsInvDiag, epsInvOffDiag;...
                  z0, -1*epsInvOffDiag, epsInvDiag];

    assert(approxIsEqual(epsMuSysTM*epsMuSysTM_Inv, speye(3*Nx*Ny)));
    assert(approxIsEqual(epsMuSysTE*epsMuSysTE_Inv, speye(3*Nx*Ny)));
    assert(ishermitian(epsMuSysTM_Inv));
    assert(ishermitian(epsMuSysTE_Inv));
    assert(issparse(epsMuSysTM_Inv));
    assert(issparse(epsMuSysTE_Inv));

    % constructing and checking M^(1/2)
    epsSqrtDiag = diag(sparse(reshape(epsSqrtDiag,Nx*Ny,1)));
    epsSqrtOffDiag = diag(sparse(reshape(epsSqrtOffDiag,Nx*Ny,1)));
    muSqrtDiag = diag(sparse(reshape(muSqrtDiag,Nx*Ny,1)));
    muSqrtOffDiag = diag(sparse(reshape(muSqrtOffDiag,Nx*Ny,1)));
    
    epsMuSysTM_Sqrt = [muSqrtDiag, muSqrtOffDiag, z0;...
                  -1*muSqrtOffDiag, muSqrtDiag, z0;...
                  z0, z0, diag(sqrt(diag(epsDiag)))];
    epsMuSysTE_Sqrt = [muSqrtDiag, z0, z0;...
                  z0, epsSqrtDiag, epsSqrtOffDiag;...
                  z0, -1*epsSqrtOffDiag, epsSqrtDiag];

    assert(approxIsEqual(epsMuSysTM_Sqrt*epsMuSysTM_Sqrt, epsMuSysTM));
    assert(approxIsEqual(epsMuSysTE_Sqrt*epsMuSysTE_Sqrt, epsMuSysTE));
    assert(ishermitian(epsMuSysTM_Sqrt));
    assert(ishermitian(epsMuSysTE_Sqrt));
    assert(issparse(epsMuSysTM_Sqrt));
    assert(issparse(epsMuSysTE_Sqrt));

    % constructing and checking M^(-1/2)
    epsInvSqrtDiag = diag(sparse(reshape(epsInvSqrtDiag,Nx*Ny,1)));
    epsInvSqrtOffDiag = diag(sparse(reshape(epsInvSqrtOffDiag,Nx*Ny,1)));
    muInvSqrtDiag = diag(sparse(reshape(muInvSqrtDiag,Nx*Ny,1)));
    muInvSqrtOffDiag = diag(sparse(reshape(muInvSqrtOffDiag,Nx*Ny,1)));
    
    epsMuSysTM_InvSqrt = [muInvSqrtDiag, muInvSqrtOffDiag, z0;...
                  -1*muInvSqrtOffDiag, muInvSqrtDiag, z0;...
                  z0, z0, diag(sparse(1./sqrt(diag(epsDiag))))];
    epsMuSysTE_InvSqrt = [muInvSqrtDiag, z0, z0;...
                  z0, epsInvSqrtDiag, epsInvSqrtOffDiag;...
                  z0, -1*epsInvSqrtOffDiag, epsInvSqrtDiag];

    assert(approxIsEqual(epsMuSysTM_Sqrt*epsMuSysTM_InvSqrt, speye(3*Nx*Ny)));
    assert(approxIsEqual(epsMuSysTE_Sqrt*epsMuSysTE_InvSqrt, speye(3*Nx*Ny)));
    assert(approxIsEqual(epsMuSysTM_InvSqrt*epsMuSysTM_InvSqrt, epsMuSysTM_Inv));
    assert(approxIsEqual(epsMuSysTE_InvSqrt*epsMuSysTE_InvSqrt, epsMuSysTE_Inv));
    assert(approxIsEqual(epsMuSysTM_InvSqrt*epsMuSysTM*epsMuSysTM_InvSqrt, speye(3*Nx*Ny)));
    assert(approxIsEqual(epsMuSysTE_InvSqrt*epsMuSysTE*epsMuSysTE_InvSqrt, speye(3*Nx*Ny)));
    assert(ishermitian(epsMuSysTM_InvSqrt));
    assert(ishermitian(epsMuSysTE_InvSqrt));
    assert(issparse(epsMuSysTM_InvSqrt));
    assert(issparse(epsMuSysTE_InvSqrt));

end