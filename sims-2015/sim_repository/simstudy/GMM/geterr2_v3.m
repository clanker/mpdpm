function [sse, pred] = geterr2_v3(X, GMout, mn, sd, verbose, yind)
   % geterr(mat,y,lambda,mu,sigma) will return SSE for predictions 
   %   for matrix X given GMout (Gaussian mixture fit) of lambda, mu, sigma.
   %   y must be first column of X or else yind must change.
   lambda = GMout.PComponents;
   mu = GMout.mu;
   if size(GMout.Sigma,1) == 1
      sigma = zeros(size(GMout.Sigma,2), size(GMout.Sigma,2), size(GMout.Sigma,3));
      for j = 1:size(GMout.Sigma,3)
         sigma(:,:,j) = diag(squeeze(GMout.Sigma(1,:,j)));
      end
   else
      sigma = GMout.Sigma;
   end
   yt = X(:,yind);
   X(:,yind) = 0;

   p = size(mu,2);
   nte = size(X,1);
   ncl = size(mu,1);
   xcol = setdiff(1:p,yind);
   lik = zeros(nte,ncl); % posterior probabilities
   for j = 1:ncl 
       lik(:,j) = lambda(j) * mvnpdf(X(:,xcol), mu(j,xcol),...
           sigma(xcol,xcol,j));
   end
   yp = ones(nte,ncl) * diag(mu(:,yind)); % expected values per cluster
   for j = 1:ncl
       Xdiff = X(:,xcol) - (ones(nte,p-1) * diag(mu(j,xcol)));
       Sinv = inv(sigma(xcol,xcol,j));
       yp(:,j) = yp(:,j) + Xdiff * (Sinv * sigma(xcol,yind,j));    
   end
   pred = sum(lik .* yp, 2) ./ sum(lik, 2);
   pred = pred * sd(1) + mn(1);
   if (verbose) 
       disp(sum((pred - yt).^2)/sum((yt - mean(yt)).^2));
   end
   sse = sum((pred - yt).^2);
end