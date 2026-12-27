function cyclo_waterfall(xax,alphax,z,color)
%
% Draws one filled curve for each cyclic frequency.
%
% Author: drohm
%--------------------------------------------------------------------------
figure; hold on
xax = xax(:).';
for k = length(alphax):-1:1
    xp = [xax(1) xax xax(end)];
    zp = [0 z(k,:) 0];
    patch(xp,alphax(k)*ones(size(xp)),zp,color,'FaceAlpha',0.9,'EdgeColor','k');
end
hold off; grid on; axis tight; view([-150 20])
