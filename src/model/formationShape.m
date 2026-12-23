function spec = formationShape(spec, B)
%FORMATIONSHAPE Formation shape of Sec. 6.3, eq. (119): nulling baseline B,
%   imaging baseline 6B and combiner height 12B (benchmark: 25 x 150 x 300 m
%   and 80 x 480 x 960 m). Sets the fields of a formation spec (p.init or
%   p.target); call deriveFormations afterwards.
spec.nulling = B;
spec.imaging = 6*B;
spec.height = 12*B;
end
