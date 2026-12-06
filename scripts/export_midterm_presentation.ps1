param([Parameter(Mandatory=$true)][string]$Job)
$ErrorActionPreference = 'Stop'
$taskJob = Get-Content -LiteralPath $Job -Raw -Encoding UTF8 | ConvertFrom-Json
$taskApp = $null
$taskPresentation = $null
$taskOwned = $false
$taskPriorAlerts = $null
try {
    try { $taskApp = [Runtime.InteropServices.Marshal]::GetActiveObject('PowerPoint.Application') }
    catch { $taskApp = New-Object -ComObject PowerPoint.Application; $taskOwned = $true }
    foreach ($taskExisting in $taskApp.Presentations) {
        if ($taskExisting.FullName -eq $taskJob.pptx -or $taskExisting.FullName -eq $taskJob.source) {
            throw 'The target presentation is open. Preserve the open document before regenerating it.'
        }
    }
    $taskPriorAlerts = $taskApp.DisplayAlerts
    $taskApp.DisplayAlerts = 1
    # Open only our generated input, without a presentation window.
    $taskPresentation = $taskApp.Presentations.Open($taskJob.source, 0, 0, 0)
    $taskVersion = $taskApp.Version
    $taskPresentation.SaveAs($taskJob.pptx, 24, -1)
    # PowerPoint's native PDF exporter uses the same rendering as recording.
    $taskPresentation.SaveAs($taskJob.pdf, 32)
    $taskOverflows = @()
    foreach ($taskSlide in $taskPresentation.Slides) {
        foreach ($taskShape in $taskSlide.Shapes) {
            if ($taskShape.HasTextFrame -and $taskShape.TextFrame.HasText) {
                $taskHeight = [double]$taskShape.TextFrame2.TextRange.BoundHeight
                if ($taskHeight -gt [double]$taskShape.Height + 2) {
                    $taskOverflows += @{slide=$taskSlide.SlideIndex;shape=$taskShape.Name;text_height=$taskHeight;shape_height=[double]$taskShape.Height}
                }
            }
        }
    }
    $taskResult = @{powerpoint_version=$taskVersion;slide_count=$taskPresentation.Slides.Count;native_pdf_export=$true;pptx_embed_fonts_requested=$true;text_overflow_candidates=$taskOverflows;opened_without_window=$true}
    $taskResult | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath $taskJob.report -Encoding UTF8
    Write-Output 'PowerPoint saved the font-embedded presentation and exported its PDF.'
} finally {
    if ($taskPresentation) { $taskPresentation.Close(); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskPresentation) }
    if ($taskApp) {
        if ($null -ne $taskPriorAlerts) { $taskApp.DisplayAlerts = $taskPriorAlerts }
        if ($taskOwned -and $taskApp.Presentations.Count -eq 0) { $taskApp.Quit() }
        [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskApp)
    }
}
