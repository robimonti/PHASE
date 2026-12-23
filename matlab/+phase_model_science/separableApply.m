function out = separableApply(op,action,M)
%SEPARABLEAPPLY Products with the covariance factored by separableFactor.
%   'solve'    C\M                 (columns are observation vectors)
%   'multiply' C*M
%   'whiten'   W*M with W'*W = inv(C); W has nt*np rows
%   'rows'     M*W (rows of M live in the whitened space)
M = full(double(M));
switch action
    case 'solve'
        out = zeros(op.n,size(M,2));
        for k = 1:size(M,2)
            z = complete(op,M(:,k)); p = P(op,z);
            if ~isempty(op.schur), p = p - P(op,fill(op,op.schur'\(op.schur\p(op.missing)))); end
            out(:,k) = p(op.observed);
        end
    case 'multiply'
        out = zeros(op.n,size(M,2));
        for k = 1:size(M,2)
            z = complete(op,M(:,k)); z = op.Kt*z*op.Ks + op.noise.*z;
            out(:,k) = z(op.observed);
        end
    case 'whiten'
        out = zeros(op.nt*op.np,size(M,2));
        for k = 1:size(M,2)
            z = complete(op,M(:,k)); a = H(op,z);
            if ~isempty(op.schur)
                p = Ht(op,a); a = a - H(op,fill(op,op.schur'\(op.schur\p(op.missing))));
            end
            out(:,k) = a(:);
        end
    case 'rows'
        out = zeros(size(M,1),op.n);
        for k = 1:size(M,1)
            p = Ht(op,reshape(M(k,:),op.nt,op.np));
            if ~isempty(op.schur), p = p - P(op,fill(op,op.schur'\(op.schur\p(op.missing)))); end
            out(k,:) = p(op.observed)';
        end
end
end

function z = complete(op,v), z = zeros(op.nt,op.np); z(op.observed) = v; end
function z = fill(op,v), z = zeros(op.nt,op.np); z(op.missing) = v; end
function a = H(op,z), a = sqrt(op.E).*(op.U'*(op.s.*z)*op.V); end
function z = Ht(op,a), z = op.s.*(op.U*(sqrt(op.E).*a)*op.V'); end
function z = P(op,z), z = Ht(op,H(op,z)); end
