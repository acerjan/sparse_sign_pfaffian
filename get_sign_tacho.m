function [detPsg,detDsg] = get_sign_tacho(MAT)
    %save MAT MAT;
    n = size(MAT,1);
    m = size(MAT,2);

    %tacho('option', 'verbose');
    tacho('option', 'method', 'sk');
    tacho('option', 'dofs-per-node', 2);
    tacho('option', 'small-problem-thres', 200);
    %tacho('option', 'max-match');
    tacho('option', 'max-weight', 4);
    %tacho('option', 'scale-mat');

    rval = 0;
    detPsg = 1.0;
    detDsg = 0.0;
    rval = tacho('setup', MAT);
    if (rval ~= 0)
        fprintf(1,"\n > tacho.setup returned %d <\n\n",rval);
        return
    end
    rval = tacho('factor', MAT);
    if (rval ~= 0)
        fprintf(1,"\n > tacho.factor returned %d <\n\n",rval);
        return
    end
    if false
        D = tacho('diag');
        % Get the sign of D
        Dactive = D(2:2:end);
        detDsg = prod(sign(Dactive));
    else
        detDsg = tacho('pfaffian');
    end
    tacho('cleanup');
    if true
        RHS = randn(n,1);
        %fprintf(1,' calling tachoMex(solve)\n');
        SOL = tacho('solve', RHS);
        r = RHS - MAT*SOL;
        nrmr = norm(r);
        nrmb = norm(RHS);
        fprintf(1,'residual = %e / %e = %e\n',nrmr,nrmb,nrmr/nrmb);
    end
    fprintf(1,' detD = %d\n', detDsg);

end
