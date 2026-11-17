function sourcemodel = build_sourcemodel(dipole_info)
% Builds a FieldTrip sourcemodel struct from dipole_info and converts to metres.

sourcemodel.pos    = dipole_info(:, 1:3);
sourcemodel.ori    = dipole_info(:, 4:6);
sourcemodel.inside = ones(size(dipole_info, 1), 1);
sourcemodel.unit   = 'mm';
sourcemodel        = ft_convert_units(sourcemodel, 'm');
end
