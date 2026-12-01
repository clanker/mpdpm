cd '/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/rungmms/pred_v3'
path(path, '..')

%%%%%
% Start here for GMM analysis.
%%%%%
warning('off','stats:gmdistribution:FailedToConvergeReps');
warning('off','stats:gmdistribution:IllCondCov');
datacode = 'ch';
sep = 1;
cvfolds = 4;
tol1 = 1e-7;

for seedno = 1:10
   path_csv = strcat('../../csvfiles/', datacode, '1f', num2str(seedno), 'a.csv');
   dat = csvread(path_csv);
   std_means = dat(1,:);
   std_std = dat(2,:);
   train = dat(3:sep:end,:);
   path_csv = strcat('../../csvfiles/', datacode, '1f', num2str(seedno), 'b.csv');
   test = csvread(path_csv);

   usediag = false;
    if usediag
       covtype = 'diagonal';
    else
       covtype = 'full';
    end

    ntr = size(train,1);
    nte = size(test,1);
    p = size(train,2);
    %repl1 = ceil(2*p^(2/3));
    repl1 = 0;
    if usediag
       nparms = 2*p+1;
    else
       nparms = 0.5*(p+3)*p+1;
    end
    kmax = floor(ntr / (1.25*nparms));
    rng(seedno);  % reset RNG
    cvid = randsample(1:cvfolds,ntr,true);  % i-fold CV ids

    fprintf(' +++ Starting Dataset %s:  Seed %i, size %i x %i, (%i), Max %i - Repl %i\n', ...
       datacode,seedno, ntr,p,nte, kmax, repl1);
    kmax = min(120, kmax);
    cverr = Inf * ones(1,kmax+5);

    starttime = now;
    k = 18; % based on initial results, likely best is between 40 and 70
    cvtry = true;
%     if seedno == 1
%         cverr(75) = 0;
%         cvtry = false;
%     else
    if seedno == 2
        k = 87;
    elseif seedno == 1 || seedno == 3 || seedno == 4
%         cverr(55) = 0;
%         cvtry = false;
%     elseif seedno == 4
        continue
    elseif seedno == 5
        k = 70;
    end
    cvover = 0;
    while(cvtry)
        if k < 48
            k = k + 2;
        elseif k < 60 
            k = k + 1;
        elseif k < 72
            k = k + 2;
        else
            k = k + 3;
        end
        repl1 = ceil(k^(1/6)); % CHNG -> 2 % ?? less?? (Completely changed)
        rng(seedno+k);
        tryflag = true;
        tries = 0;
        maxiter1 = 2000;
        while tryflag && tries < 5
            tryflag = false;
            try
                kerr = getcverr_v3(train, k, cvid, repl1, maxiter1, tol1, usediag);
            catch err
                fprintf(' Try catch error for %s/%i/%i (%i)\n',...
                    datacode,seedno,k,tries);
                tries = tries + 1;
                tryflag = true;
            end
        end
        if sum(kerr > cverr) >= 3
           cvover = cvover + min(6, sum(kerr > cverr));
        end
        if sum(kerr > cverr) < 3
           cvover = floor(cvover / 2.0);
        end
        if cvover >= 50 || k >= kmax
            cvtry = false;
        end
        if tryflag
            cvtry = false;
            kerr = Inf;
        end
        cverr(k) = kerr;
        totaltime = (now - starttime)*60*24;
        disp([k, kerr, cvover, find(cverr == min(cverr)), kerr/min(cverr), totaltime]);
    end

    kopt = find(cverr == min(cverr));
    if kopt == 1
       continue
    end

    rng(2015);
    GMout = gmdistribution.fit(train, kopt, 'CovType', covtype, 'Replicates', 10,...
        'Regularize', 1e-8, 'SharedCov', false, 'Options',...
        statset('Display', 'off', 'MaxIter', maxiter1, 'TolFun', tol1));
    [testsse, predvals] = geterr2_v3(test, GMout, std_means, std_std, false, 1);
    totsse = sum((test(:,1) - mean(test(:,1))).^2);
    errrate = testsse/totsse;
    totaltime = (now - starttime)*3600*24;
    fprintf(' +++ Dataset %s, Seed %i (k=%i)  error: %f, [%3.3f / %4.3f],  time: %f\n\n',...
        datacode,seedno,kopt,errrate,testsse,totsse,totaltime);

    % use 'gmfinal6.csv' for official dim6 runs
    dlmwrite(strcat('../res_v3/res_gmm_FINAL',datacode,'.csv'),...
        [seedno, testsse, totsse, errrate, totaltime, ...
        kopt, k, cvover, cverr], '-append');

    save(strcat('../res_v3/pred_gmm_FINAL',datacode,num2str(seedno),'.mat'), 'predvals');
end



