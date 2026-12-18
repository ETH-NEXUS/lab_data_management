import { describe, expect, it } from 'vitest'
import type { ColumnDef } from '@tanstack/vue-table'
import { createInventoryStockProjectColumn } from '~/components/inventory/stock-table/inventory-stock-table.project-column'
import type { TableRow } from '~/components/tables/base-data-table.utils'
import type { InventoryStockListItem } from '~/types/inventory'
import { getStockProjectName, parseProjectIdText, toProjectIdText } from '~/utils/inventoryStockProject'

const t = (key: string): string => key

describe('getStockProjectName', () => {
  it('returns the name of the project', () => {
    expect(getStockProjectName({ project: { id: 4, name: '2026_snl_aceto_cloneorder' } })).toBe(
      '2026_snl_aceto_cloneorder',
    )
  })

  it('returns null without a project', () => {
    expect(getStockProjectName({ project: null })).toBeNull()
  })

  it('returns null for a project with an empty name', () => {
    expect(getStockProjectName({ project: { id: 4, name: '  ' } })).toBeNull()
  })
})

describe('createInventoryStockProjectColumn', () => {
  const column = createInventoryStockProjectColumn(t) as ColumnDef<TableRow, unknown> & {
    accessorFn: (row: TableRow, index: number) => unknown
  }

  it('uses the id the backend sorts the project name by', () => {
    expect(column.id).toBe('project')
  })

  it('gives the project name as the value of a row', () => {
    const stock = { id: 14, project: { id: 4, name: 'Aceto' } } as InventoryStockListItem

    expect(column.accessorFn(stock as unknown as TableRow, 0)).toBe('Aceto')
  })

  it('gives no value for a stock entry without a project, and keeps such rows last', () => {
    const stock = { id: 14, project: null } as InventoryStockListItem

    expect(column.accessorFn(stock as unknown as TableRow, 0)).toBeUndefined()
    expect(column.sortUndefined).toBe('last')
  })
})

describe('parseProjectIdText', () => {
  it('reads the id of the chosen project', () => {
    expect(parseProjectIdText('4')).toBe(4)
  })

  it('returns null for the "No project" option', () => {
    expect(parseProjectIdText('')).toBeNull()
  })

  it('returns null for text that is not a project id', () => {
    expect(parseProjectIdText('abc')).toBeNull()
    expect(parseProjectIdText('0')).toBeNull()
    expect(parseProjectIdText('4.5')).toBeNull()
  })
})

describe('toProjectIdText', () => {
  it('gives the select value of a project', () => {
    expect(toProjectIdText({ id: 4 })).toBe('4')
  })

  it('gives the "No project" option without a project', () => {
    expect(toProjectIdText(null)).toBe('')
    expect(toProjectIdText(undefined)).toBe('')
  })
})
