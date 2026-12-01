function cverr = getcverr_v3(X, k, cvid, repl1, maxiter1, tol1, usediag)
    % gets cross-validation err for GM fit
    cvfolds = max(cvid);
    cverr = 0;
    if usediag
       covtype = 'diagonal';
    else
       covtype = 'full';
    end
    try
        %for cvno = 1:cvfolds
        for cvno = 1   % changed to single validation set
            idno = (cvid == cvno);

            out1 = gmdistribution.fit(X(~idno,:), k, 'CovType', covtype, ...
                'Replicates', repl1, 'Regularize', 1e-8, 'SharedCov', false, ...
                'Options', statset('Display', 'off', ...
                       'MaxIter', maxiter1, 'TolFun', tol1));
            cverr = cverr + geterr_v3(X(idno,:), out1, false, 1);
        end
    catch ME
        disp(ME.identifier);
        cverr = 9e9;
    end
end