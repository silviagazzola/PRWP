function A = diags(a)
n = length(a(:));
A = spdiags(a(:),0,n,n);