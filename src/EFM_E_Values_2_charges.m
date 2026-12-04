function E=EFM_E_Values_2_charges(Q1,Q2,CM)
%EFM_E_VALUES_2_CHARGES  Field (V/m) at the mills from TWO point charges over a conducting plane (image included).
    e_0=8.854e-12; c=2*pi*e_0;
    dx1=CM(:,1)-Q1(2); dy1=CM(:,2)-Q1(3); R1=dx1.^2+dy1.^2+Q1(4)^2;
    dx2=CM(:,1)-Q2(2); dy2=CM(:,2)-Q2(3); R2=dx2.^2+dy2.^2+Q2(4)^2;
    E=-((Q1(1)*Q1(4))./(c*R1.^(3/2))+(Q2(1)*Q2(4))./(c*R2.^(3/2)));
end
