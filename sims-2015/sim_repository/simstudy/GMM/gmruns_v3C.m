%% For V3 runs: Xdim=5, 15
% This is for final Dim d runs.
addpath('~/Documents/final/matlab');
warning('off','stats:gmdistribution:IllCondCov');
for seedno = 8:25

   usediag = false;
   for d = [8,16]
      dchar=num2str(d);
      dirname = strcat('~/Documents/final/matlab/tc_v3/tc',dchar);
      dirsave = '~/Documents/final/matlab/results_v3';

      caserange = 4;
      if d == 8
         if seedno == 8;
            caserange = [];
         elseif seedno > 16
            caserange = [2,4,6,8,10];
         end
      end
      if d == 16
         if seedno == 9
            caserange = [4,6,8,10];
         elseif seedno > 9
            caserange = [2,4,6,8,10];
         end
      end
      for caseno = caserange 

          if usediag
             covtype = 'diagonal';
          else
             covtype = 'full';
          end
          train = csvread(strcat(dirname,'_',num2str(caseno),...
              '/train',num2str(seedno),'.csv')); 
          test = csvread(strcat(dirname,'_',num2str(caseno),...
              '/test',num2str(seedno),'.csv')); 

          % cvfolds = 5;
          % changed for Xdim=6:
          cvfolds = 10;
          maxiter1 = 5000;
          tol1 = 1e-6;

          ntr = size(train,1);
          nte = size(test,1);
          p = size(train,2);
          repl1 = ceil(6*p^(2/3));
          % changed:
      %        repl1 = ceil(5*p^0.75);
      %          repl1 = ceil(10*p^0.75);
          if usediag
             nparms = 2*p+1;
          else
             nparms = 0.5*(p+3)*p+1;
          end
          % kmax = floor(ntr / (1.25*nparms));
          % changed to avoid overfitting GMM:  
          kmax = floor(ntr / (1.1*nparms));
          rng(seedno);  % reset RNG
          cvid = randsample(1:cvfolds,ntr,true);  % i-fold CV ids

          cverr = Inf * ones(1,20);
          % will start at 2 mixtures, end when k > 12 & cverr > 1.25*min(cverr)
          fprintf(' +++ Starting dim %i: Case %i, Seed %i\n',p-1,caseno,seedno);
          kmax = min(20, kmax);
          starttime = now;
          k = 1;
          % changed for Xdim=6:
          % k = 0;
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
                      kerr = getcverr(train, k, cvid, repl1, maxiter1, tol1, usediag);
                  catch err
                      fprintf(' Try catch error for %i/%i/%i/%i (%i)\n',...
                          d,caseno,seedno,k,tries);
                      tries = tries + 1;
                      tryflag = true;
                  end
              end
              kover = sum(kerr > cverr);
   %            if kover > 3
   %                cvover = cvover + round(100*k/8)/100;
   %            else
              % changed for speed:
              if kover > 6
                 kover = 6;
              end
              cvover = cvover + kover - 1;
              cvover = max(0, cvover);
   %            if cvover >= 4 || k >= kmax
   %                cvtry = false;
   %            end
              if kover < 2
                 cvover = floor(cvover/2);
              end
              if cvover >= 12 || k >= kmax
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
          if kopt == 1
             continue
          end

          rng(25*caseno+seedno);
          out1 = gmdistribution.fit(train, kopt, 'CovType', covtype, 'Replicates', 5*repl1,...
              'Regularize', 1e-6, 'SharedCov', false, 'Options',...
              statset('Display', 'off', 'MaxIter', maxiter1, 'TolFun', tol1));
          out1b.mu = out1.mu;
          out1b.Sigma = out1.Sigma;
          out1b.PComponents = out1.PComponents;
          GMout = gmdistribution.fit(train, kopt, 'CovType', covtype,...
              'Regularize', 1e-6, 'SharedCov', false, 'Start', out1b, 'Options',...
              statset('Display', 'final', 'MaxIter', 10000, 'TolFun', 1e-12));
          testsse = geterr(test, GMout, false, 1);
          totsse = sum((test(:,1) - mean(test(:,1))).^2);
          errrate = testsse/totsse;
          totaltime = (now - starttime)*3600*24;
          fprintf(' +++ dim %i: Case %i Seed %i (k=%i)  error: %f,  time: %f\n\n',...
              p-1,caseno,seedno,kopt,errrate,totaltime);

          % use 'gmfinal6.csv' for official dim6 runs
          dlmwrite(strcat(dirsave,'/resfinal',dchar,'C.csv'),...
              [p-1, caseno, seedno, errrate, totaltime, ...
              kopt, k, kover, cvover, totsse, cverr], '-append');
      end

   end
   
end

