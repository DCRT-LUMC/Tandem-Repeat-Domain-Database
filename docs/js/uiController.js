export class UIController {
    constructor() {
        this.activeButton = null;
    }

    displayProteinInfo(info, repeats) {
        document.getElementById('proteinTitle').textContent = 
            `Focused view of ${info.repeatType} repeat domains in protein ${info.uniProtId} (${info.geneName})`;
            
        document.getElementById('uniprotLink').textContent = info.uniProtId;
        document.getElementById('uniprotLink').href = `https://www.uniprot.org/uniprotkb/${info.uniProtId}`;

        // NEW: Protein name + canonical-UniProt (as provided by your JSON processing)
        document.getElementById('uniProtDescription').textContent = info.uniProtDescription || 'Unknown';
        document.getElementById('canonicalUniProtId').textContent = info.canonicalUniProtId || info.uniProtId || 'Unknown';
        
        document.getElementById('geneName').textContent = info.geneName;
        document.getElementById('repeatType').textContent = info.repeatType;
        document.getElementById('status').textContent = info.status;
        
        // Add aliases to the protein info section
        document.getElementById('aliases').textContent = Array.isArray(info.aliases) ? 
            info.aliases.join(', ') : (info.aliases || 'None');
        
        // Genomic information (without aliases now)
        document.getElementById('chromosome').textContent = info.chrom;
        document.getElementById('strand').textContent = info.strand === '+' ? 'Forward (+)' : 'Reverse (-)';
        document.getElementById('genomicRange').textContent = info.genomicRange || 'Not available';
        
        // Update repeat summary
        const summaryDetails = (info.repeatTypeDetails && info.repeatTypeDetails.length)
            ? info.repeatTypeDetails
            : Object.entries(info.repeatTypeCounts || {}).map(([type, count]) => ({ type, count, assessment: '' }));
        const repeatSummaryText = summaryDetails
            .map(d => `${d.count} ${d.type} repeat${d.count === 1 ? '' : 's'}` +
                (d.assessment ? ` (${d.assessment.toLowerCase()})` : ''))
            .join(', ');
        
        document.getElementById('repeatSummary').textContent =
            `Protein ${info.uniProtId} (${info.geneName}) contains ${repeatSummaryText} in positions:`;
        
        // Create repeat list items
        const repeatList = document.getElementById('repeatList');
        repeatList.innerHTML = '';
        repeats.forEach(repeat => {
            const li = document.createElement('li');
            li.textContent = `${repeat.label}: ${repeat.start}-${repeat.end} (${repeat.length} amino acids)`;
            repeatList.appendChild(li);
        });
        
        // Update external links
        this.updateExternalLinks(info);
        
        // Create legend for repeats
        this.createLegend(repeats);
    }

    updateExternalLinks(info) {
        const ensemblLink = document.getElementById('ensemblLink');
        ensemblLink.href = `https://www.ensembl.org/Homo_sapiens/Search/Results?q=${info.geneName}`;
        
        const genecardsLink = document.getElementById('genecardsLink');
        genecardsLink.href = `https://www.genecards.org/cgi-bin/carddisp.pl?gene=${info.geneName}`;
        
        const pdbLink = document.getElementById('pdbLink');
                const pdbQuery = {
            query: {
                type: "group",
                logical_operator: "and",
                nodes: [
                    {
                        type: "terminal",
                        service: "text",
                        parameters: {
                            attribute: "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                            operator: "exact_match",
                            value: info.uniProtId
                        }
                    },
                    {
                        type: "terminal",
                        service: "text",
                        parameters: {
                            attribute: "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name",
                            operator: "exact_match",
                            value: "UniProt"
                        }
                    }
                ]
            },
            return_type: "entry"
        };
        pdbLink.href = `https://www.rcsb.org/search?request=${encodeURIComponent(JSON.stringify(pdbQuery))}`;
    }

    createLegend(repeats) {
        const legend = document.getElementById('viewerLegend');
        
        // Clear existing items except the "Non-repeat regions"
        while (legend.childNodes.length > 1) {
            legend.removeChild(legend.firstChild);
        }
        
        // Add legend items for each repeat
        repeats.forEach((repeat, index) => {
            const item = document.createElement('div');
            item.className = 'legend-item';
            
            const colorBox = document.createElement('div');
            colorBox.className = 'color-box';
            colorBox.style.backgroundColor = repeat.color;
            
            const label = document.createElement('span');
            label.textContent = `${repeat.label} (${repeat.start}-${repeat.end})`;
            
            item.appendChild(colorBox);
            item.appendChild(label);
            
            // Insert at the top
            legend.insertBefore(item, legend.firstChild);
        });
    }

    updateExonDisplay(exonData) {
        const exonDataText = document.getElementById('exonDataText');

        if (exonData && exonData.exons && exonData.exons.length > 0) {
            const transcript = exonData.transcript;
            let exonHtml = `
                <p>Canonical transcript: <strong>${transcript?.transcript_id || 'Unknown'}</strong> (${transcript?.versioned_transcript_id || 'Unknown'})</p>
                <p>Exons overlapping repeats: <strong>${exonData.exons.length}</strong></p>
                
                <div class="card mb-3">
                    <div class="card-header">
                        <strong>Exon Highlighting Options</strong>
                    </div>
                    <div class="card-body">
                        <p class="mb-2">Select criteria for starring exons:</p>
                        <div class="form-check">
                            <input class="form-check-input exon-filter" type="checkbox" value="blockcount1" id="blockcount1" checked>
                            <label class="form-check-label" for="blockcount1">
                                Non-spanning repeats only = Repeat domains contained within a single exon
                            </label>
                        </div>
                        <div class="form-check">
                            <input class="form-check-input exon-filter" type="checkbox" value="blockcount1mixed" id="blockcount1mixed" checked>
                            <label class="form-check-label" for="blockcount1mixed">
                                Non-spanning repeats inclusive = At least one repeat domain is contained within a single exon but other repeats can be exon-exon spaning
                            </label>
                        </div>
                        <div class="form-check">
                            <input class="form-check-input exon-filter" type="checkbox" value="inframe" id="inframe" checked>
                            <label class="form-check-label" for="inframe">
                                In-frame exons = Exon length in nucleotides is divisible by 3
                            </label>
                        </div>
                        <div class="form-check">
                            <input class="form-check-input exon-filter" type="checkbox" value="fullycoding" id="fullycoding" checked>
                            <label class="form-check-label" for="fullycoding">
                                Fully coding exons = The exon is fully coding and does not contain non-coding sections
                            </label>
                        </div>
                        <div class="form-check">
                            <input class="form-check-input exon-filter" type="checkbox" value="singlerepeat" id="singlerepeat" checked>
                            <label class="form-check-label" for="singlerepeat">
                                Single repeat = The exon contains exactly one
                            </label>
                        </div>
                        <div class="form-check">
                            <input class="form-check-input exon-filter" type="checkbox" value="potentialonly" id="potentialonly">
                            <label class="form-check-label" for="potentialonly">
                                Potentially removable repeat types only = The repeats in the exon belong to a repeat type assessed as "Potentially removable"
                            </label>
                        </div>
                    </div>
                </div>
                
                <div class="mb-2">
                    <div class="legend-item exon-legend-item">
                        <strong>Exon Boundaries:</strong>&nbsp;Exon boundaries indicated by start and end amino acid number of the exon
                    </div>
                    <div class="legend-item exon-legend-item">
                        <strong>Coding Status:</strong>
                        <ul class="mb-0 mt-1" style="font-size: 0.9em;">
                            <li><em>Fully coding</em> - entire exon codes for protein</li>
                            <li><em>Partially coding</em> - part of exon codes for protein</li>
                        </ul>
                    </div>
                    <div class="legend-item exon-legend-item">
                        <strong>Frame Status:</strong>
                        <ul class="mb-0 mt-1" style="font-size: 0.9em;">
                            <li><em>In frame</em> - exon length in nucleotides divisible by 3</li>
                            <li><em>Out of frame</em> - exon length in nucleotides not divisble by 3</li>
                            <li><em>Contains start codon / stop codon</em> - the exon contains the start or the end of the coding sequence (5' or 3' UTR, or the first coding exon). Skipping it would remove the start or stop codon, so it is not labelled in or out of frame</li>
                        </ul>
                    </div>
                    <div class="legend-item exon-legend-item">
                        <strong>Start/End Phase:</strong>&nbsp;Reading frame position at exon boundaries (0, 1, or 2)
                    </div>
                    <div class="legend-item exon-legend-item">
                        <strong>Overlap %:</strong>&nbsp; Percentage of exon covered by repeats
                    </div>
                    <div class="legend-item exon-legend-item">
                        <strong>Overlaps Repeats:</strong>&nbsp;Repeats in the exon (for example WD4 is the fourth WD repeat of the protein)
                    </div>
                    <div class="legend-item exon-legend-item">
                        <i class="fas fa-star" style="color:#6c757d;"></i>&nbsp;&nbsp;Exons matching selected criteria (the colour of the star shows the repeat type assessment of the repeats in the exon)
                    </div>
                </div>
                ${this.buildAssessmentNote(exonData.exons)}
                <table class="table table-sm table-striped">
                    <thead>
                        <tr>
                            <th>Exon #</th>
                            <th>Exon Boundaries</th>
                            <th>Coding Status</th>
                            <th>Start Phase</th>
                            <th>End Phase</th>
                            <th>Frame Status</th>
                            <th>Overlaps Repeats</th>
                            <th>Overlap %</th>
                        </tr>
                    </thead>
                    <tbody id="exonTableBody">
                        ${this.generateExonTableRows(exonData.exons)}
                    </tbody>
                </table>
            `;
            
            exonDataText.innerHTML = exonHtml;
            
            // Add event listeners to checkboxes
            document.querySelectorAll('.exon-filter').forEach(checkbox => {
                checkbox.addEventListener('change', () => {
                    this.updateExonTableStars(exonData.exons);
                });
            });
            
            // Apply stars immediately
            setTimeout(() => this.updateExonTableStars(exonData.exons), 0);
        } else {
            exonDataText.textContent = "No exon data available for this protein or the repeat regions.";
        }
    }

    generateExonTableRows(exons) {
        let rowsHtml = '';
        
        exons.forEach(exon => {
            const hasFlags = Array.isArray(exon.repeat_regions) && exon.repeat_regions.some(r => this.flagInfo(r.assessment));
            const repeatLabels = !exon.repeat_regions ? "Unknown" :
                (hasFlags
                    ? exon.repeat_regions.map(r => `<span class="me-2" style="white-space:nowrap;">${this.flagDot(r.assessment)}${r.label}</span>`).join(' ')
                    : exon.repeat_regions.map(r => r.label).join(", "));
            const allPotential = Array.isArray(exon.repeat_regions) && exon.repeat_regions.length > 0 &&
                exon.repeat_regions.every(r => r.assessment === 'Potentially removable');
            
            const frameStatus = this.formatFrameStatus(exon.frame_status);
            const codingStatus = this.formatCodingStatus(exon.coding_status);
            const startPhase = this.formatPhase(exon.start_phase);
            const endPhase = this.formatPhase(exon.end_phase);
            const exonBoundaries = this.formatExonBoundaries(exon.repeat_start, exon.repeat_end);
            
            rowsHtml += `
                <tr data-exon-id="${exon.exon_id}" 
                    data-blockcount1="${exon.has_blockcount_1 === true && !exon.has_higher_blockcount}"
                    data-inframe="${(exon.frame_status === 'in_frame' || exon.frame_status === 'in-frame')}" 
                    data-fullycoding="${exon.coding_status === 'fully_coding'}"
                    data-singlerepeat="${Array.isArray(exon.repeat_regions) && exon.repeat_regions.length === 1}"
                    data-flag="${this.exonFlagKey(exon)}"
                    data-allpotential="${allPotential}">
                    <td class="exon-number">${exon.exon_number}</td>
                    <td>${exonBoundaries}</td>
                    <td>${codingStatus}</td>
                    <td>${startPhase}</td>
                    <td>${endPhase}</td>
                    <td>${frameStatus}</td>
                    <td>${repeatLabels}</td>
                    <td>${exon.overlap_percentage ? exon.overlap_percentage + '%' : 'Unknown'}</td>
                </tr>
            `;
        });
        
        return rowsHtml;
    }

    flagInfo(assessment) {
        const flags = {
            'Potentially removable': { key: 'potentially', dot: '#017f82', badge: 'background-color:#017f82;color:#fff;' },
            'Unlikely removable': { key: 'unlikely', dot: '#4a3ca0', badge: 'background-color:#e9e6f7;color:#382c84;' },
            'Unclear': { key: 'unclear', dot: '#8b95a5', badge: 'background-color:#eef1f5;color:#475569;border:1px solid #cbd5e1;' }
        };
        return flags[assessment] || null;
    }

    flagDot(assessment, size = 11) {
        const f = this.flagInfo(assessment);
        if (!f) return '';
        return `<span title="${assessment}" style="display:inline-block;width:${size}px;height:${size}px;border-radius:50%;background-color:${f.dot};margin-right:5px;vertical-align:middle;"></span>`;
    }

    // Most cautious flag of the repeats in an exon: unlikely > unclear > potentially
    exonFlagKey(exon) {
        const keys = (exon.repeat_regions || []).map(r => this.flagInfo(r.assessment)).filter(Boolean).map(f => f.key);
        if (keys.length === 0) return 'none';
        if (keys.includes('unlikely')) return 'unlikely';
        if (keys.includes('unclear')) return 'unclear';
        return 'potentially';
    }

    buildAssessmentNote(exons) {
        const byType = new Map();
        (exons || []).forEach(exon => (exon.repeat_regions || []).forEach(r => {
            if (r.assessment && !byType.has(r.repeatType)) byType.set(r.repeatType, r.assessment);
        }));
        if (byType.size === 0) return '';
        const items = [...byType.entries()].map(([type, a]) => {
            const f = this.flagInfo(a) || this.flagInfo('Unclear');
            return `<span class="me-4" style="white-space:nowrap;">${this.flagDot(a, 14)}${type} repeats: <span class="badge" style="${f.badge}font-size:0.95rem;">${a}</span></span>`;
        }).join('');
        return `<div class="card mb-3" style="border:2px solid #382c84;">
            <div class="card-body py-2">
                <div style="font-size:1.15rem;"><strong>Repeat type assessment</strong></div>
                <div class="text-muted mb-2" style="font-size:0.85rem;">First pass, for the repeat type as a whole, not for the individual repeats or exons shown below. The dots next to the repeats and the colour of the stars use the same colours.</div>
                <div style="font-size:1.1rem;">${items}</div>
            </div>
        </div>`;
    }

    updateExonTableStars(exons) {
        const blockcount1Selected = document.getElementById('blockcount1').checked;
        const blockcount1MixedSelected = document.getElementById('blockcount1mixed').checked;
        const inframeSelected = document.getElementById('inframe').checked;
        const fullycodingSelected = document.getElementById('fullycoding').checked;
        const singleRepeatSelected = document.getElementById('singlerepeat').checked;
        const potentialOnlySelected = document.getElementById('potentialonly').checked;
        const starColours = { potentially: '#017f82', unlikely: '#4a3ca0', unclear: '#8b95a5' };
        
        const rows = document.querySelectorAll('#exonTableBody tr');
        rows.forEach(row => {
            const exonNumberCell = row.querySelector('.exon-number');
            
            const meetsBlockCountCriteria = !blockcount1Selected || row.dataset.blockcount1 === "true";
            const meetsBlockCountMixedCriteria = !blockcount1MixedSelected || row.dataset.blockcount1 === "true" || row.dataset.blockcount1 === "false";
            const meetsInFrameCriteria = !inframeSelected || row.dataset.inframe === "true";
            const meetsFullyCodingCriteria = !fullycodingSelected || row.dataset.fullycoding === "true";
            const meetsSingleRepeatCriteria = !singleRepeatSelected || row.dataset.singlerepeat === "true";
            
            const meetsPotentialCriteria = !potentialOnlySelected || row.dataset.allpotential === "true";
            
            const isSpecialExon = meetsBlockCountCriteria && meetsBlockCountMixedCriteria && meetsInFrameCriteria && meetsFullyCodingCriteria && meetsSingleRepeatCriteria && meetsPotentialCriteria;
            
            if (isSpecialExon) {
                const exonNumber = exonNumberCell.textContent.trim().split(' ')[0];
                const starColour = starColours[row.dataset.flag];
                exonNumberCell.innerHTML = starColour
                    ? `${exonNumber} <i class="fas fa-star" style="color:${starColour};" title="Matches selected criteria"></i>`
                    : `${exonNumber} <i class="fas fa-star text-success" title="Matches selected criteria"></i>`;
            } else {
                const exonNumber = exonNumberCell.textContent.trim().split(' ')[0];
                exonNumberCell.textContent = exonNumber;
            }
        });
    }
    formatPhase(phase) {
        return phase !== undefined ? phase : 'Unknown';
    }

    formatCodingStatus(status) {
        if (!status) return 'Unknown';
        
        // Convert to lowercase and handle various formats
        const normalizedStatus = status.toString().toLowerCase().trim();
        
        if (normalizedStatus === 'fully_coding' || normalizedStatus === 'fully coding') return 'Fully coding';
        if (normalizedStatus === 'partially_coding' || normalizedStatus === 'partially coding' || normalizedStatus === 'partial_coding') return 'Partially coding';
        if (normalizedStatus === 'non_coding' || normalizedStatus === 'non coding') return 'Non coding';
        
        // If no match found, capitalize first letter and replace underscores with spaces
        return status.toString().replace(/_/g, ' ').replace(/\b\w/g, l => l.toUpperCase());
    }

    formatFrameStatus(status) {
        if (!status) return 'Unknown';
        if (status === 'in-frame' || status === 'in_frame') return 'In frame';
        if (status === 'out-of-frame' || status === 'out_of_frame') return 'Out of frame';
        if (status === 'start_codon') return 'Contains start codon';
        if (status === 'stop_codon') return 'Contains stop codon';
        if (status === 'start_and_stop_codon') return 'Contains start and stop codon';
        if (status === 'non_coding') return 'Non-coding';
        if (status === 'maintained') return 'Maintained';
        if (status === 'not-maintained' || status === 'not_maintained') return 'Not maintained';
        return status;
    }

    formatExonBoundaries(start, end) {
        // Handle invalid boundary values
        if (start === -1 || end === -1 || start === '-1' || end === '-1' || 
            !start || !end || start === 'undefined' || end === 'undefined') {
            return 'N/A';
        }
        return `${start}-${end}`;
    }

    setActiveButton(button) {
        try {
            document.querySelectorAll('.view-button').forEach(btn => {
                if (btn.id !== 'exonBoundariesBtn') {
                    btn.classList.remove('active');
                }
            });
            
            if (button.id !== 'exonBoundariesBtn') {
                button.classList.add('active');
            }
            this.activeButton = button;
        } catch (error) {
            console.error("Error in setActiveButton:", error);
        }
    }

    showError(message) {
        document.getElementById('loading').style.display = 'none';
        document.getElementById('errorContainer').style.display = 'block';
        document.getElementById('errorMessage').textContent = message;
    }

    showProteinDetails() {
        document.getElementById('loading').style.display = 'none';
        document.getElementById('proteinDetails').style.display = 'block';
    }

    toggleSection(sectionId) {
        const section = document.getElementById(sectionId);
        const button = event.currentTarget;
        
        if (section.classList.contains('collapsed')) {
            section.classList.remove('collapsed');
            button.innerHTML = button.innerHTML.replace('Show', 'Hide').replace('fa-eye', 'fa-eye-slash');
        } else {
            section.classList.add('collapsed');
            button.innerHTML = button.innerHTML.replace('Hide', 'Show').replace('fa-eye-slash', 'fa-eye');
        }
    }
}
