function exportFigure(fig,pathValue)
%EXPORTFIGURE Save a report figure as PNG (300 dpi) and as .fig.
%   phase_model_beta.exportFigure(FIG, PATHVALUE) writes FIG to the PNG file
%   PATHVALUE (exportgraphics, or print as a fallback) and a .fig copy next
%   to it. It raises PHASE_Model_beta:figureExportFailed if the PNG is
%   missing or empty, since Python later embeds it in the Excel report.

folder = fileparts(pathValue);
if ~isfolder(folder), mkdir(folder); end
drawnow;
try
    exportgraphics(fig,pathValue,'Resolution',300);
catch
    print(fig,pathValue,'-dpng','-r300');
end
[folder,base]=fileparts(pathValue);
savefig(fig,fullfile(folder,[base '.fig']));
drawnow;
if ~isfile(pathValue)
    error('PHASE_Model_beta:figureExportFailed', ...
        'MATLAB did not create the report figure: %s',pathValue);
end
info = dir(pathValue);
if isempty(info) || info.bytes == 0
    error('PHASE_Model_beta:figureExportFailed', ...
        'MATLAB created an empty report figure: %s',pathValue);
end
end
