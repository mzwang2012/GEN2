function maxDist = max_dist(P, Q, opt)
    %Given P and Q, compute smallest distance between each point in Q and P
    %   Detailed explanation goes here
    % Compute squared norms of P and Q
    P_norms = sum(P.^2, 1); % 1 x n vector
    Q_norms = sum(Q.^2, 1); % 1 x k vector
    
    % Compute the squared distance matrix D (n x k)
    D = bsxfun(@plus, P_norms.', Q_norms) - 2 * (P.' * Q);
    
    % Ensure no negative distances due to numerical errors
    D = max(D, 0);
    
    % if Q is a subset of P, exclude diagonal elements of D
    % if(nargin > 2 && strcmp(opt,'s'))
    %     [n,~] = size(D);
    %     D = D + 1e6*eye(n);
    % end
    
    % Find the maximal distances and their indices
    [maxDistSq, ~] = max(D, [], 1);
    
    % Compute actual distances
    maxDist = sqrt(maxDistSq);
    
    end
    
    