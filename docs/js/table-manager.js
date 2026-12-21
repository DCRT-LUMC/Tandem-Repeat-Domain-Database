class TableManager {
    constructor() {
        this.table = null;
        this.tableData = [];
    }

       /**
     * Initialize DataTable with configuration
     */
    initializeTable(tableData) {
        this.tableData = tableData;
    
        this.table = $('#proteinTable').DataTable({
            data: tableData,
            columns: this.getColumnConfiguration(),
            order: [[1, 'asc']],
            pageLength: 15,
            lengthMenu: [10, 15, 25, 50, 100],
            dom: 'lfrtip',
            responsive: true,
            columnDefs: this.getColumnDefinitions(),
            language: this.getLanguageConfiguration(),
            initComplete: function () {
                const searchBox = $('#proteinTable_filter');
                $('#datatableSearchSlot').append(searchBox);
            }
        });
    
        $('#proteinTable_wrapper').prepend(TableManager.buildAssessmentLegend());
        this.setupCustomSearch();
        return this.table;
    }
        /**
     * Get column configuration for DataTable
     */
    getColumnConfiguration() {
        return [
            { 
                data: 'chromosome',
                title: 'Chrom.'
            },
            { 
                data: 'gene',
                title: 'Gene Name'
            },
            { 
                data: 'aliasString',
                title: 'Aliases',
                render: this.renderAliases.bind(this)
            },
            { 
                data: 'uniprotId',
                title: 'UniProt ID'
            },
            { 
                data: 'repeatType',
                title: 'Repeat Type',
                render: this.renderRepeatType
            },
            { 
                data: 'repeatCount',
                title: 'Repeat Count',
                render: this.renderRepeatCount
            },
            { 
                data: 'status',
                title: 'Status',
                render: this.renderStatus
            },
            { 
                data: 'eligibility',
                title: 'Eligibility',
                render: this.renderEligibility
            },
            {
                data: 'uniprotId',
                title: 'Actions',
                render: this.renderActions,
                orderable: false
            }
        ];
    }

    /**
     * Get column width definitions
     */
    getColumnDefinitions() {
        return [
            { width: "6%", targets: 0 },
            { width: "9%", targets: 1 },
            { width: "10%", targets: 2 },
            { width: "10%", targets: 3 },
            { width: "26%", targets: 4 },
            { width: "8%", targets: 5, className: "text-center" },
            { width: "9%", targets: 6, className: "text-center" },
            { width: "9%", targets: 7, className: "text-center" },
            { width: "13%", targets: 8, className: "text-center", orderable: false }
        ];
    }

    /**
     * Get language configuration for DataTable
     */
    getLanguageConfiguration() {
        return {
            search: "<i class='fas fa-search'></i> Search (genes, aliases, proteins):",
            paginate: {
                first: '<i class="fas fa-angle-double-left"></i>',
                previous: '<i class="fas fa-angle-left"></i>',
                next: '<i class="fas fa-angle-right"></i>',
                last: '<i class="fas fa-angle-double-right"></i>'
            }
        };
    }

    /**
     * Render aliases column
     */
    renderAliases(data, type, row) {
        if (type === 'display') {
            if (!data || data === '') return '<span class="text-muted">-</span>';
            if (data.length > 50) {
                const truncated = data.substring(0, 47) + '...';
                return `<span title="${data}">${truncated}</span>`;
            }
            return data;
        }
        return row.searchableText || data || '';
    }

    /**
     * Render repeat count with badge
     */
    renderRepeatType(data, type, row) {
        if (type !== 'display') return data;
        const details = row.repeatTypeDetails;
        if (!details || details.length === 0) return data || '';
        return details.map(d =>
            `<div style="min-height:28px;display:flex;align-items:center;">${TableManager.flagDot(d.assessment)}<span>${d.type}</span></div>`
        ).join('');
    }

    /**
     * Colour of the repeat type assessment (same colours as on the entry pages)
     */
    static flagColour(assessment) {
        const colours = {
            'Potentially removable': '#017f82',
            'Unlikely removable': '#4a3ca0',
            'Unclear': '#8b95a5'
        };
        return colours[assessment] || null;
    }

    static flagDot(assessment, size = 11) {
        const colour = TableManager.flagColour(assessment);
        if (!colour) return '';
        return `<span title="${assessment}" style="display:inline-block;flex:none;width:${size}px;height:${size}px;border-radius:50%;background-color:${colour};margin-right:7px;"></span>`;
    }

    /**
     * Legend for the dots in the Repeat Type column
     */
    static buildAssessmentLegend() {
        const defs = [
            ['Potentially removable', 'Skipping one repeat may leave a protein that still folds and works, because the remaining repeats can still pack together.'],
            ['Unlikely removable', 'The repeats depend on each other to build one closed structure (for example a ring), so removing one is expected to disrupt the fold.'],
            ['Unclear', 'Not enough structural information to judge, or the repeat type is poorly characterised.']
        ];
        const items = defs.map(([a, text]) => `<div style="flex:1 1 260px;min-width:240px;">
                <div style="font-size:1.2rem;font-weight:600;">${TableManager.flagDot(a, 17)}${a}</div>
                <div style="font-size:1rem;margin-top:2px;">${text}</div>
            </div>`).join('');
        return `<div id="assessmentLegend" style="border:2px solid #382c84;border-radius:10px;padding:14px 20px;margin:20px 0 16px 0;background:#fff;">
            <div style="font-size:1.3rem;font-weight:600;margin-bottom:8px;">Repeat type assessment</div>
            <div style="display:flex;flex-wrap:wrap;gap:12px 28px;">${items}</div>
            <div class="text-muted" style="font-size:0.95rem;margin-top:10px;">First pass, for the repeat type as a whole, not for individual repeats or exons.</div>
        </div>`;
    }

    renderRepeatCount(data, type, row) {
        if (type !== 'display') return data;
        const details = row.repeatTypeDetails;
        if (!details || details.length === 0) return `<span class="badge bg-primary">${data}</span>`;
        return details.map(d =>
            `<div style="min-height:28px;display:flex;align-items:center;justify-content:center;"><span class="badge bg-primary">${d.count}</span></div>`
        ).join('');
    }

    /**
     * Render status with appropriate badge
     */
    renderStatus(data) {
        if (!data) return '<span class="badge bg-secondary">Unknown</span>';
        
        let displayText = 'Unknown';
        let badgeClass = 'bg-info';
        
        const lowercaseStatus = data.toLowerCase();
        if (lowercaseStatus === 'reviewed' || 
            (lowercaseStatus.includes('reviewed') && !lowercaseStatus.includes('unreviewed'))) {
            displayText = 'Reviewed';
            badgeClass = 'trx-teal';
        } else if (lowercaseStatus.includes('unreviewed')) {
            displayText = 'Unreviewed';
            badgeClass = 'bg-secondary';
        }
        
        return `<span class="badge ${badgeClass}" title="${data}">${displayText}</span>`;
    }

    /**
     * Render eligibility with colored badges
     */
    renderEligibility(data, type, row) {
        if (type === 'display') {
            let badgeClass = 'bg-secondary';
            let text = data || 'N/A';
            
            if (data === '1') {
                badgeClass = 'trx-teal'
            } else if (data === '2') {
                return `<span class="badge" style="background-color:#3b7ea8;color:#fff;">${text}</span>`;
            } else if (data === 'N/A') {
                badgeClass = 'bg-secondary';
            }
            
            return `<span class="badge ${badgeClass}">${text}</span>`;
        }
        return data || 'N/A';
    }

    /**
     * Render actions column
     */
    renderActions(data) {
        return `<a href="detail.html?id=${data}" class="action-button">
            <i class="fas fa-eye"></i> View Details
        </a>`;
    }

    /**
     * Setup custom search functionality
     */
    setupCustomSearch() {
        $.fn.dataTable.ext.search.push((settings, searchData, index, rowData, counter) => {
            if (settings.nTable.id !== 'proteinTable') {
                return true;
            }
            
            const searchTerm = settings.oPreviousSearch.sSearch;
            if (!searchTerm) {
                return true;
            }
            
            const searchableContent = [
                rowData.gene || '',
                rowData.uniprotId || '',
                rowData.repeatType || '',
                rowData.chromosome || '',
                rowData.searchableText || ''
            ].join(' ').toLowerCase();
            
            return searchableContent.includes(searchTerm.toLowerCase());
        });
    }

    /**
     * Get table instance
     */
    getTable() {
        return this.table;
    }

    /**
     * Get table data
     */
    getTableData() {
        return this.tableData;
    }
}
