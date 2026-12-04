function E=EFM_E_Values_1_charge(Q,CM)
%EFM_E_VALUES_1_CHARGE  Field (V/m) at the mills from ONE point charge Q=[q x y z] over a conducting plane (image included).
    e_0=8.854e-12; c=2*pi*e_0;
    dx=CM(:,1)-Q(2); dy=CM(:,2)-Q(3); R2=dx.^2+dy.^2+Q(4)^2;
    E=-(Q(1)*Q(4))./(c*R2.^(3/2));
end
