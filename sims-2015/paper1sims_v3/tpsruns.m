%% This is for final Dim d runs.
cd('/Users/clanker/Documents/Archive13/research/final/paper1sims_v3')
d=8;
dchar=num2str(d);
dirname = strcat('tc_v3/tc',dchar);
dirsave = 'matres';

for seedno = 1:25
    
   for caseno = 1:10

       seedno=1;
       caseno=1;
       train = csvread(strcat(dirname,'_',num2str(caseno),...
           '/train',num2str(seedno),'.csv')); 
       test = csvread(strcat(dirname,'_',num2str(caseno),...
           '/test',num2str(seedno),'.csv')); 

       out=tpaps(train(:,2:3)', train(:,1)', 1);
       out=csaps(train(:,2:2)', train(:,1)', 1);
       
       
       cvfolds = 5;
       maxiter1 = 5000;
       tol1 = 1e-6;

       ntr = size(train,1);
       nte = size(test,1);
       p = size(train,2);
       repl1 = ceil(6*p^(2/3));
       nparms = 0.5*(p+1)*(p+4)+1;
       kmax = floor(ntr / (1.25*nparms));
       rng(seedno);  % reset RNG
       cvid = randsample(1:cvfolds,ntr,true);  % i-fold CV ids

       cverr = Inf * ones(1,20);
       % will start at 2 mixtures, end when k > 12 & cverr > 1.25*min(cverr)
       fprintf(' +++ Starting dim %i: Case %i, Seed %i\n',p-1,caseno,seedno);
       kmax = min(20, kmax);
       starttime = now;
       k = 1;
       cvtry = true;
       cvover = 0;
       while(cvtry)
           k = k+1;
           rng(caseno+seedno+k);
           tryflag = true;
           tries = 0;
           while tryflag && tries < 5
               tryflag = false;
               try
                   kerr = getcverr(train, k, cvid, repl1, maxiter1, tol1);
               catch err
                   fprintf(' Try catch error for %i/%i/%i/%i (%i)\n',...
                       d,caseno,seedno,k,tries);
                   tries = tries + 1;
                   tryflag = true;
               end
           end
           kover = sum(kerr > cverr);
           if kover > 3
               cvover = cvover + round(100*k/8)/100;
           else
               cvover = max(0, cvover-1);
           end
           if cvover >= 4 || k >= kmax
               cvtry = false;
           end
           if tryflag
               cvtry = false;
               kerr = Inf;
           end
           cverr(k) = kerr;
           disp([k, kerr, kover, cvover, find(cverr == min(cverr)), kerr/min(cverr)]);
       end

       kopt = find(cverr == min(cverr));

       out1 = gmdistribution.fit(train, kopt, 'CovType', 'full', 'Replicates', 3*repl1,...
           'Regularize', 0, 'SharedCov', false, 'Options',...
           statset('Display', 'off', 'MaxIter', maxiter1, 'TolFun', tol1));
       out1b.mu = out1.mu;
       out1b.Sigma = out1.Sigma;
       out1b.PComponents = out1.PComponents;
       GMout = gmdistribution.fit(train, kopt, 'CovType', 'full',...
           'Regularize', 0, 'SharedCov', false, 'Start', out1b, 'Options',...
           statset('Display', 'final', 'MaxIter', 10000, 'TolFun', 1e-12));
       testsse = geterr(test, GMout, false, 1);
       totsse = sum((test(:,1) - mean(test(:,1))).^2);
       errrate = testsse/totsse;
       totaltime = (now - starttime)*3600*24;
       fprintf(' +++ dim %i: Case %i Seed %i (k=%i)  error: %f,  time: %f\n\n',...
           p-1,caseno,seedno,kopt,errrate,totaltime);

       % use 'gmfinal6.csv' for official dim6 runs
       dlmwrite(strcat(dirsave,'/gmfinal',dchar,'.csv'),...
           [p-1, caseno, seedno, errrate, totaltime, ...
           kopt, k, kover, cvover, totsse, cverr], '-append');
   end

end
