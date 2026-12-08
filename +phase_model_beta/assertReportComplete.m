function assertReportComplete(app,folder)
%ASSERTREPORTCOMPLETE Fail the run if any Excel formatting step failed.
%   phase_model_beta.assertReportComplete(APP, FOLDER) raises
%   PHASE_Model_beta:reportIncomplete when APP.ReportFormattingErrors is not
%   empty. Results and workbook are already saved in FOLDER; the error makes
%   sure an incomplete report is never reported as a successful run.
%
%   See also phase_model_beta.runReportCommand.
if ~isempty(app.ReportFormattingErrors)
    error('PHASE_Model_beta:reportIncomplete', ...
        ['Modelling results and workbook were saved in %s, but %d report formatting step(s) failed. ' ...
         'The report is incomplete; check the preceding log for the failed formatting step. ' ...
         'First failure: %s'],folder,numel(app.ReportFormattingErrors),app.ReportFormattingErrors{1});
end
end
