function [NM,DK]=Kernel_Constructor(CM)
%KERNEL_CONSTRUCTOR  OFM network matrix: NM = (TT)\T for mill positions CM (Koshak 2007, Eqs. 17-20).
    T=[CM(:,1).^2+CM(:,2).^2,-2*CM(:,1),-2*CM(:,2),ones(size(CM,1),1)];
    DK=T; NM=(T'*T)\T';
end
