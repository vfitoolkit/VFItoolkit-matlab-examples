function [value,hours]=GuerrieriLorenzoni2017_IndirectReturn(ap,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours)
% GUERRIERILORENZONI2017_INDIRECTRETURN Maximize period utility conditional on bond choice.
%
% INPUTS:
% ap:     Scalar next-quarter bond holdings.
% a:      Scalar current bond holdings.
% z:      Scalar labor productivity, zero for an unemployed household.
% r:      Scalar quarterly net interest rate.
% gamma:  Scalar curvature of utility from consumption.
% psi:    Scalar weight on utility from leisure.
% eta:    Scalar curvature of utility from leisure.
% phi:    Scalar borrowing limit, with feasible bonds satisfying ap >= -phi.
% v:      Scalar quarterly unemployment benefit.
% B:      Scalar government bonds maturing this quarter.
% Bprime: Scalar government bonds issued this quarter.
% omega:  Scalar leisure-utility adjustment, zero under flexible prices.
% nhours: Scalar number of equally spaced hours choices on [0,1].
%
% OUTPUTS:
% value: Scalar maximum period utility, or -Inf if the bond choice is infeasible.
% hours: Scalar selected hours. Ties between the two candidates favor lower hours.

q=1/(1+r);
net=a-0.0607*v-B+q*Bprime+v*(z==0)-q*ap;
lo=0;
hi=nhours-1;
if z>0 && ap>=-phi
    % The return is concave in hours. The continuous optimum lies between
    % the last positive and first nonpositive marginal return on the grid.
    while hi-lo>1
        mid=floor((lo+hi)/2);
        d=mid/(nhours-1);
        c=net+z*d;
        if c<=0 || z*(1-d)^eta > psi/(1-omega)*c^gamma
            lo=mid;
        else
            hi=mid;
        end
    end
else
    hi=0;
end
hours=lo/(nhours-1);
value=GuerrieriLorenzoni2017_ReturnFn(hours,ap,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega);
other=hi/(nhours-1);
alt=GuerrieriLorenzoni2017_ReturnFn(other,ap,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega);
if alt>value
    value=alt;
    hours=other;
end

end %end function
